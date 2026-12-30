#![forbid(unsafe_code)]

//! Incremental RFC 1952 input using osh-vcfeval's DEFLATE tables and CRC implementation.

use super::{decode_huffman_until, dynamic_tables, extend_crc, BitReader, HuffmanTable};
use std::io::{self, Read};

const HISTORY: usize = 32 * 1024;
const OUTPUT_STEP: usize = 16 * 1024;
// A literal needs at most 15 bits; a match needs at most 48 bits for >=3 bytes.
// This also covers a complete stored block and the largest dynamic table header.
const LOOKAHEAD: usize = 128 * 1024;

fn invalid(message: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message.into())
}

enum Phase {
    Header,
    Block,
    Trailer,
}

/// Decodes concatenated gzip members without retaining the whole file or member.
pub struct GzipReader<R> {
    source: R,
    input: Vec<u8>,
    pos: usize,
    bit: u8,
    eof: bool,
    phase: Phase,
    tables: Option<(HuffmanTable, HuffmanTable)>,
    final_block: bool,
    output: Vec<u8>,
    delivered: usize,
    crc: u32,
    size: u32,
    failed: bool,
}

impl<R: Read> GzipReader<R> {
    pub fn new(source: R) -> Self {
        Self {
            source,
            input: Vec::new(),
            pos: 0,
            bit: 0,
            eof: false,
            phase: Phase::Header,
            tables: None,
            final_block: false,
            output: Vec::new(),
            delivered: 0,
            crc: !0,
            size: 0,
            failed: false,
        }
    }

    fn fill(&mut self, required: usize) -> io::Result<()> {
        if self.input.len() - self.pos >= required || self.eof {
            return Ok(());
        }
        let mut used = self.input.len() - self.pos;
        self.input.copy_within(self.pos.., 0);
        self.pos = 0;
        self.input.resize(LOOKAHEAD * 2, 0);
        while used < self.input.len() {
            match self.source.read(&mut self.input[used..]) {
                Ok(0) => {
                    self.eof = true;
                    break;
                }
                Ok(n) => used += n,
                Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                Err(e) => return Err(e),
            }
            if used >= required {
                break;
            }
        }
        self.input.truncate(used);
        Ok(())
    }

    fn bytes(&mut self, n: usize) -> io::Result<&[u8]> {
        self.fill(n)?;
        if self.input.len() - self.pos < n {
            return Err(invalid("truncated gzip header or trailer"));
        }
        self.pos += n;
        Ok(&self.input[self.pos - n..self.pos])
    }

    fn header(&mut self) -> io::Result<bool> {
        self.fill(1)?;
        if self.pos == self.input.len() {
            return Ok(false);
        }
        let header = self.bytes(10)?;
        if header[..3] != [31, 139, 8] || header[3] & 0xe0 != 0 {
            return Err(invalid("invalid gzip header"));
        }
        let flags = header[3];
        let mut crc = extend_crc(!0, header);
        if flags & 4 != 0 {
            let extra = self.bytes(2)?;
            crc = extend_crc(crc, extra);
            let n = u16::from_le_bytes(extra.try_into().unwrap()) as usize;
            crc = extend_crc(crc, self.bytes(n)?);
        }
        for flag in [8, 16] {
            if flags & flag != 0 {
                loop {
                    let byte = self.bytes(1)?;
                    crc = extend_crc(crc, byte);
                    if byte[0] == 0 {
                        break;
                    }
                }
            }
        }
        if flags & 2 != 0 && u16::from_le_bytes(self.bytes(2)?.try_into().unwrap()) != (!crc as u16)
        {
            return Err(invalid("gzip header CRC mismatch"));
        }
        self.output.clear();
        self.delivered = 0;
        self.crc = !0;
        self.size = 0;
        self.phase = Phase::Block;
        Ok(true)
    }

    fn block(&mut self) -> io::Result<()> {
        self.fill(LOOKAHEAD)?;
        let past = self.output.len().min(HISTORY);
        let discard = self.output.len() - past;
        self.output.copy_within(discard.., 0);
        self.output.truncate(past);
        self.delivered = past;
        let mut bits = BitReader::new(&self.input[self.pos..]);
        bits.read_bits(self.bit).map_err(invalid)?;
        if self.tables.is_none() {
            self.final_block = bits.read_bits(1).map_err(invalid)? != 0;
            match bits.read_bits(2).map_err(invalid)? {
                0 => {
                    bits.align_to_byte();
                    let len = bits.read_aligned_u16().map_err(invalid)?;
                    if len != !bits.read_aligned_u16().map_err(invalid)? {
                        return Err(invalid("stored block length mismatch"));
                    }
                    let end = bits.byte_pos + usize::from(len);
                    self.output.extend_from_slice(
                        bits.input
                            .get(bits.byte_pos..end)
                            .ok_or_else(|| invalid("truncated stored block"))?,
                    );
                    bits.byte_pos = end;
                }
                1 => {
                    self.tables = Some((HuffmanTable::fixed_lit_len(), HuffmanTable::fixed_dist()))
                }
                2 => self.tables = Some(dynamic_tables(&mut bits).map_err(invalid)?),
                _ => return Err(invalid("reserved DEFLATE block type")),
            }
        }
        if let Some((lit, dist)) = &self.tables {
            if decode_huffman_until(&mut bits, lit, dist, &mut self.output, past + OUTPUT_STEP)
                .map_err(invalid)?
            {
                self.tables = None;
            }
        }
        if self.tables.is_none() && self.final_block {
            bits.align_to_byte();
            self.phase = Phase::Trailer;
        }
        let consumed_bits = bits.byte_pos * 8 - usize::from(bits.bit_cnt);
        self.pos += consumed_bits / 8;
        self.bit = (consumed_bits % 8) as u8;
        self.crc = extend_crc(self.crc, &self.output[past..]);
        self.size = self.size.wrapping_add((self.output.len() - past) as u32);
        Ok(())
    }

    fn next_output(&mut self) -> io::Result<bool> {
        while self.delivered == self.output.len() {
            match self.phase {
                Phase::Header => {
                    if !self.header()? {
                        return Ok(false);
                    }
                }
                Phase::Block => self.block()?,
                Phase::Trailer => {
                    let trailer = self.bytes(8)?;
                    let crc = u32::from_le_bytes(trailer[..4].try_into().unwrap());
                    let size = u32::from_le_bytes(trailer[4..].try_into().unwrap());
                    if crc != !self.crc || size != self.size {
                        return Err(invalid("gzip member CRC32 or ISIZE mismatch"));
                    }
                    self.phase = Phase::Header;
                }
            }
        }
        Ok(true)
    }
}

impl<R: Read> Read for GzipReader<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        if self.failed {
            return Err(invalid("gzip stream previously failed validation"));
        }
        match self.next_output() {
            Ok(false) => Ok(0),
            Err(e) => {
                self.failed = true;
                Err(e)
            }
            Ok(true) => {
                let n = buf.len().min(self.output.len() - self.delivered);
                buf[..n].copy_from_slice(&self.output[self.delivered..self.delivered + n]);
                self.delivered += n;
                Ok(n)
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::super::{crc32, deflate_raw};
    use super::*;
    use std::io::Cursor;

    fn member(raw: &[u8]) -> Vec<u8> {
        // Exercise optional header fields, including a checked header CRC.
        let mut gz = vec![
            31, 139, 8, 30, 0, 0, 0, 0, 0, 255, 2, 0, 3, 4, b'x', 0, b'y', 0,
        ];
        gz.extend((crc32(&gz) as u16).to_le_bytes());
        gz.extend(deflate_raw(raw));
        gz.extend(crc32(raw).to_le_bytes());
        gz.extend((raw.len() as u32).to_le_bytes());
        gz
    }

    #[test]
    fn gzip_stream_refills_history_and_verifies_each_member() {
        let mut state = 7u32;
        let noisy: Vec<u8> = (0..380_000)
            .map(|_| {
                state ^= state << 13;
                state ^= state >> 17;
                state ^= state << 5;
                state as u8
            })
            .collect();
        let repeated = b"repeated-ACGT-123456789".repeat(16_384);
        let mut gz = member(&noisy);
        gz.extend(member(&[]));
        gz.extend(member(&repeated));
        let expected = [noisy.as_slice(), repeated.as_slice()].concat();
        let mut read = GzipReader::new(Cursor::new(&gz));
        let mut out = Vec::new();
        let mut piece = [0; 127];
        loop {
            let n = read.read(&mut piece).unwrap();
            if n == 0 {
                break;
            }
            out.extend_from_slice(&piece[..n]);
        }
        assert_eq!(out, expected);
        for at in [18, gz.len() - 8, gz.len() - 1] {
            let mut bad = gz.clone();
            bad[at] ^= 1;
            assert!(GzipReader::new(&bad[..])
                .read_to_end(&mut Vec::new())
                .is_err());
        }
        assert!(GzipReader::new(&gz[..gz.len() - 3])
            .read_to_end(&mut Vec::new())
            .is_err());
    }
}
