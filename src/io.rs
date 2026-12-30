#![forbid(unsafe_code)]

//! Minimal buffered byte/text readers with transparent GZIP / BGZF auto-decompression.

use std::path::Path;

/// Read raw bytes from `path`, transparently decompressing GZIP or parallel
/// `BGZF` streams when the `[0x1f, 0x8b]` magic header is present.
pub fn read_bytes_auto(path: &Path) -> Result<Vec<u8>, String> {
    let raw = std::fs::read(path).map_err(|e| format!("read {}: {}", path.display(), e))?;
    if raw.len() >= 2 && raw[0] == 0x1f && raw[1] == 0x8b {
        crate::bgzf::decompress_gz(&raw, 4)
            .map_err(|e| format!("decompress {}: {}", path.display(), e))
    } else {
        Ok(raw)
    }
}

/// Read UTF-8 text from `path`, transparently decompressing GZIP or parallel
/// `BGZF` streams when the `[0x1f, 0x8b]` magic header is present.
pub fn read_string_auto(path: &Path) -> Result<String, String> {
    let bytes = read_bytes_auto(path)?;
    String::from_utf8(bytes).map_err(|e| format!("UTF-8 decode {}: {}", path.display(), e))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bgzf::compress_bgzf;

    #[test]
    fn reads_plain_and_bgzf_transparently() {
        let dir = std::env::temp_dir().join("osh_vcfeval_io_test");
        let _ = std::fs::create_dir_all(&dir);
        let payload = b"##fileformat=VCFv4.2
#CHROM	POS	ID	REF	ALT
chr1	10	.	A	G
";
        let plain_p = dir.join("plain.vcf");
        let gz_p = dir.join("comp.vcf.gz");
        std::fs::write(&plain_p, payload).expect("write plain");
        std::fs::write(&gz_p, compress_bgzf(payload, 2)).expect("write bgzf");
        assert_eq!(read_bytes_auto(&plain_p).expect("read plain"), payload);
        assert_eq!(read_bytes_auto(&gz_p).expect("read bgzf"), payload);
        assert_eq!(
            read_string_auto(&gz_p).expect("read utf8"),
            std::str::from_utf8(payload).unwrap()
        );
        let _ = std::fs::remove_dir_all(&dir);
    }
}
