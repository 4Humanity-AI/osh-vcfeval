#![forbid(unsafe_code)]

//! Write sorted, small-variant VCF and its TBI index from the same block layout.

use super::{compress_bgzf, deflate_chunk_bgzf, reg2bin, BGZF_CHUNK_SIZE, BGZF_EOF};
use crate::parallel::par_map_ordered;
use std::collections::HashSet;
use std::collections::BTreeMap;
use std::fs::{self, File};
use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};

#[derive(Default)]
struct Sequence {
    name: String,
    last_pos: usize,
    first_record: u64,
    last_record_end: u64,
    records: u64,
    bins: BTreeMap<u16, Vec<(u64, u64)>>,
    windows: Vec<u64>,
}

fn invalid(message: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message)
}

#[derive(Default)]
struct TabixState {
    sequences: Vec<Sequence>,
    seen: HashSet<String>,
}

impl TabixState {
    fn record_line(&mut self, line: &str, start: usize, end_off: usize, block_offsets: &[u64]) -> io::Result<()> {
        if line.starts_with('#') {
            return Ok(());
        }
        let mut fields = line.trim_end().split('\t');
        let chrom = fields
            .next()
            .filter(|s| !s.is_empty())
            .ok_or_else(|| invalid("missing VCF CHROM"))?;
        let pos: usize = fields
            .next()
            .and_then(|s| s.parse().ok())
            .filter(|p| *p > 0)
            .ok_or_else(|| invalid("invalid VCF POS"))?;
        let reference = fields
            .nth(1)
            .filter(|s| !s.is_empty())
            .ok_or_else(|| invalid("missing VCF REF"))?;
        let beg = pos - 1;
        let end = beg
            .checked_add(reference.len())
            .filter(|x| *x <= 1 << 29)
            .ok_or_else(|| invalid("VCF record exceeds TBI coordinate limit"))?;
        if self.sequences.last().map(|s| s.name.as_str()) != Some(chrom) {
            if !self.seen.insert(chrom.to_string()) {
                return Err(invalid("VCF contig repeated out of order"));
            }
            self.sequences.push(Sequence {
                name: chrom.to_string(),
                ..Sequence::default()
            });
        }
        let seq = self.sequences.last_mut().expect("sequence initialized");
        if pos < seq.last_pos {
            return Err(invalid("VCF positions are not sorted"));
        }
        seq.last_pos = pos;
        let vo = (block_offsets[start / BGZF_CHUNK_SIZE] << 16) | (start % BGZF_CHUNK_SIZE) as u64;
        let next = (block_offsets[end_off / BGZF_CHUNK_SIZE] << 16) | (end_off % BGZF_CHUNK_SIZE) as u64;
        if seq.records == 0 {
            seq.first_record = vo;
        }
        seq.last_record_end = next;
        seq.records += 1;
        let chunks = seq.bins.entry(reg2bin(beg as i32, end as i32)).or_default();
        if let Some(last) = chunks.last_mut().filter(|last| last.1 >> 16 == vo >> 16) {
            last.1 = next;
        } else {
            chunks.push((vo, next));
        }
        let last_window = (end - 1) >> 14;
        if seq.windows.len() <= last_window {
            seq.windows.resize(last_window + 1, 0);
        }
        for first in &mut seq.windows[(beg >> 14)..=last_window] {
            if *first == 0 {
                *first = vo;
            }
        }
        Ok(())
    }

    fn finish_index(self) -> io::Result<Vec<u8>> {
        let mut index = b"TBI\x01".to_vec();
        let names_len: usize = self.sequences.iter().map(|seq| seq.name.len() + 1).sum();
        for n in [self.sequences.len(), 2, 1, 2, 0, b'#' as usize, 0, names_len] {
            index.extend(
                i32::try_from(n)
                    .map_err(|_| invalid("TBI header exceeds i32"))?
                    .to_le_bytes(),
            );
        }
        for seq in &self.sequences {
            index.extend(seq.name.as_bytes());
            index.push(0);
        }
        for seq in self.sequences {
            index.extend((seq.bins.len() as i32 + 1).to_le_bytes());
            for (bin, chunks) in seq.bins {
                index.extend(u32::from(bin).to_le_bytes());
                index.extend((chunks.len() as i32).to_le_bytes());
                for (beg, end) in chunks {
                    index.extend(beg.to_le_bytes());
                    index.extend(end.to_le_bytes());
                }
            }
            index.extend(37450u32.to_le_bytes());
            index.extend(2i32.to_le_bytes());
            for n in [seq.first_record, seq.last_record_end, seq.records, 0] {
                index.extend(n.to_le_bytes());
            }
            index.extend((seq.windows.len() as i32).to_le_bytes());
            for window in seq.windows {
                index.extend(window.to_le_bytes());
            }
        }
        index.extend(0u64.to_le_bytes());
        Ok(index)
    }
}

#[cfg(test)]
fn index_vcf(vcf: &str, block_offsets: &[u64]) -> io::Result<Vec<u8>> {
    let mut state = TabixState::default();
    let mut offset = 0usize;
    for line in vcf.split_inclusive('\n') {
        let start = offset;
        offset += line.len();
        state.record_line(line, start, offset, block_offsets)?;
    }
    state.finish_index()
}

/// Bounded-memory streaming writer producing BGZF `.vcf.gz` + Tabix `.tbi` bit-for-bit identical
/// to batch file encoding while buffering only ~4 MiB at a time.
pub struct StreamingIndexedVcfWriter {
    writer: BufWriter<File>,
    tbi_path: PathBuf,
    threads: usize,
    offsets: Vec<u64>,
    raw_buf: Vec<u8>,
    base_abs: usize,
    comp_pos: usize,
    scan_pos: usize,
    state: TabixState,
}

impl StreamingIndexedVcfWriter {
    pub fn new(vcf_gz_path: &Path, threads: usize) -> io::Result<Self> {
        if let Some(parent) = vcf_gz_path.parent().filter(|p| !p.as_os_str().is_empty()) {
            fs::create_dir_all(parent)?;
        }
        let writer = BufWriter::new(File::create(vcf_gz_path)?);
        let tbi_path = PathBuf::from(format!("{}.tbi", vcf_gz_path.display()));
        Ok(Self {
            writer,
            tbi_path,
            threads: threads.max(1),
            offsets: vec![0u64],
            raw_buf: Vec::with_capacity(BGZF_CHUNK_SIZE * 65),
            base_abs: 0,
            comp_pos: 0,
            scan_pos: 0,
            state: TabixState::default(),
        })
    }

    pub fn write_bytes(&mut self, bytes: &[u8]) -> io::Result<()> {
        self.raw_buf.extend_from_slice(bytes);
        if self.raw_buf.len() - self.comp_pos >= BGZF_CHUNK_SIZE * 64 {
            self.flush_full_chunks()?;
        }
        Ok(())
    }

    fn flush_full_chunks(&mut self) -> io::Result<()> {
        let avail = self.raw_buf.len() - self.comp_pos;
        let full_chunks = avail / BGZF_CHUNK_SIZE;
        if full_chunks == 0 {
            return Ok(());
        }
        let compress_end = self.comp_pos + full_chunks * BGZF_CHUNK_SIZE;
        let blocks: Vec<_> = self.raw_buf[self.comp_pos..compress_end]
            .chunks(BGZF_CHUNK_SIZE)
            .collect();
        for compressed in par_map_ordered(&blocks, self.threads, |block| deflate_chunk_bgzf(block)) {
            self.writer.write_all(&compressed)?;
            self.offsets
                .push(self.offsets.last().unwrap() + compressed.len() as u64);
        }
        self.comp_pos = compress_end;
        self.index_scanned_lines()?;
        let drop_n = self.scan_pos.min(self.comp_pos);
        if drop_n > 0 {
            self.raw_buf.drain(..drop_n);
            self.base_abs += drop_n;
            self.scan_pos -= drop_n;
            self.comp_pos -= drop_n;
        }
        Ok(())
    }

    fn index_scanned_lines(&mut self) -> io::Result<()> {
        while self.scan_pos < self.comp_pos {
            let slice = &self.raw_buf[self.scan_pos..self.comp_pos];
            let Some(rel_nl) = slice.iter().position(|&b| b == b'\n') else {
                break;
            };
            let line_end = self.scan_pos + rel_nl + 1;
            let line_str = std::str::from_utf8(&self.raw_buf[self.scan_pos..line_end])
                .map_err(|_| invalid("non-UTF8 VCF line"))?;
            self.state.record_line(
                line_str,
                self.base_abs + self.scan_pos,
                self.base_abs + line_end,
                &self.offsets,
            )?;
            self.scan_pos = line_end;
        }
        Ok(())
    }

    pub fn finish(mut self) -> io::Result<()> {
        self.flush_full_chunks()?;
        if self.comp_pos < self.raw_buf.len() {
            let blocks: Vec<_> = self.raw_buf[self.comp_pos..]
                .chunks(BGZF_CHUNK_SIZE)
                .collect();
            for compressed in
                par_map_ordered(&blocks, self.threads, |block| deflate_chunk_bgzf(block))
            {
                self.writer.write_all(&compressed)?;
                self.offsets
                    .push(self.offsets.last().unwrap() + compressed.len() as u64);
            }
            self.comp_pos = self.raw_buf.len();
        }
        self.index_scanned_lines()?;
        if self.scan_pos < self.comp_pos {
            let line_str = std::str::from_utf8(&self.raw_buf[self.scan_pos..self.comp_pos])
                .map_err(|_| invalid("non-UTF8 VCF line"))?;
            self.state.record_line(
                line_str,
                self.base_abs + self.scan_pos,
                self.base_abs + self.comp_pos,
                &self.offsets,
            )?;
        }
        self.writer.write_all(&BGZF_EOF)?;
        self.writer.flush()?;
        drop(self.writer);
        let index = self.state.finish_index()?;
        fs::write(&self.tbi_path, compress_bgzf(&index, self.threads))
    }
}

#[cfg(test)]
fn write_indexed_vcf_to_paths(
    vcf_gz_path: &Path,
    tbi_path: &Path,
    vcf: &str,
    threads: usize,
) -> io::Result<()> {
    let mut writer = BufWriter::new(File::create(vcf_gz_path)?);
    let mut offsets = vec![0u64];
    for batch in vcf.as_bytes().chunks(BGZF_CHUNK_SIZE * 64) {
        let blocks: Vec<_> = batch.chunks(BGZF_CHUNK_SIZE).collect();
        for compressed in par_map_ordered(&blocks, threads, |block| deflate_chunk_bgzf(block)) {
            writer.write_all(&compressed)?;
            offsets.push(offsets.last().unwrap() + compressed.len() as u64);
        }
    }
    writer.write_all(&BGZF_EOF)?;
    writer.flush()?;
    drop(writer);
    let index = index_vcf(vcf, &offsets)?;
    fs::write(tbi_path, compress_bgzf(&index, threads))
}

/// Write a sorted VCF and its accompanying `.tbi` index at `vcf_gz_path`.
#[cfg(test)]
pub fn write_indexed_vcf_file(vcf_gz_path: &Path, vcf: &str, threads: usize) -> io::Result<()> {
    if let Some(parent) = vcf_gz_path.parent().filter(|p| !p.as_os_str().is_empty()) {
        fs::create_dir_all(parent)?;
    }
    let tbi_path = Path::new(&format!("{}.tbi", vcf_gz_path.display())).to_path_buf();
    write_indexed_vcf_to_paths(vcf_gz_path, &tbi_path, vcf, threads)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn coordinates_reject_reordering_and_tbi_overflow() {
        assert!(index_vcf("#header\n", &[0]).is_ok());
        for body in [
            "x\t2\t.\tA\nx\t1\t.\tC\n",
            "x\t1\t.\tA\ny\t1\t.\tA\nx\t1\t.\tA\n",
            "x\t536870912\t.\tAT\n",
            "x\t0\t.\tA\n",
        ] {
            assert!(index_vcf(body, &[0]).is_err());
        }
    }

    #[test]
    fn streaming_writer_matches_batch_file() {
        let mut vcf = String::from("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n");
        for i in 1..2500usize {
            vcf.push_str(&format!("chr1\t{}\t.\tA\tG\t50\tPASS\t.\n", i * 10));
        }
        let dir = std::env::temp_dir().join(format!("osh-tbi-stream-{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        let batch_p = dir.join("batch.vcf.gz");
        let stream_p = dir.join("stream.vcf.gz");
        write_indexed_vcf_file(&batch_p, &vcf, 4).unwrap();
        let mut sw = StreamingIndexedVcfWriter::new(&stream_p, 4).unwrap();
        for chunk in vcf.as_bytes().chunks(777) {
            sw.write_bytes(chunk).unwrap();
        }
        sw.finish().unwrap();
        assert_eq!(fs::read(&batch_p).unwrap(), fs::read(&stream_p).unwrap());
        assert_eq!(
            fs::read(format!("{}.tbi", batch_p.display())).unwrap(),
            fs::read(format!("{}.tbi", stream_p.display())).unwrap()
        );
        let _ = fs::remove_dir_all(&dir);
    }
}
