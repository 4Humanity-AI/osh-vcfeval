#![forbid(unsafe_code)]

//! Pure-safe-Rust IEEE 802.3 CRC32, FIPS 180-4 SHA-256, RFC 1951 DEFLATE inflate/deflate,
//! RFC 1952 multi-member GZIP, deterministic parallel Samtools `BGZF` (`t=1 == t=N`),
//! and Tabix `.tbi` streaming VCF writer (`0` external crates, `0` unsafe blocks).

use std::fmt::Write as _;

use crate::parallel::par_map_ordered;

mod gzip_reader;
pub use gzip_reader::GzipReader;

/// Canonical 28-byte Samtools `BGZF` empty EOF marker block.
pub const BGZF_EOF: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43, 0x02,
    0x00, 0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
];

mod vcf_tabix;
pub use vcf_tabix::StreamingIndexedVcfWriter;

const BGZF_CHUNK_SIZE: usize = 60 * 1024; // 61,440 bytes (< 64 KiB)

const CRC32_SB16: [[u32; 256]; 16] = {
    let mut table = [[0u32; 256]; 16];
    let mut i = 0usize;
    while i < 256 {
        let mut c = i as u32;
        let mut k = 0;
        while k < 8 {
            if (c & 1) != 0 {
                c = 0xedb8_8320 ^ (c >> 1);
            } else {
                c >>= 1;
            }
            k += 1;
        }
        table[0][i] = c;
        i += 1;
    }
    let mut slice = 1usize;
    while slice < 16 {
        let mut idx = 0usize;
        while idx < 256 {
            let prev = table[slice - 1][idx];
            table[slice][idx] = (prev >> 8) ^ table[0][(prev & 0xff) as usize];
            idx += 1;
        }
        slice += 1;
    }
    table
};

/// Compute IEEE 802.3 CRC32 checksum via compile-time Slicing-by-16 (`16` bytes/iteration).
pub fn crc32(data: &[u8]) -> u32 {
    !extend_crc(!0u32, data)
}

fn extend_crc(mut crc: u32, data: &[u8]) -> u32 {
    let mut chunks16 = data.chunks_exact(16);
    for chunk in &mut chunks16 {
        let w0 = crc ^ u32::from_le_bytes([chunk[0], chunk[1], chunk[2], chunk[3]]);
        let w1 = u32::from_le_bytes([chunk[4], chunk[5], chunk[6], chunk[7]]);
        let w2 = u32::from_le_bytes([chunk[8], chunk[9], chunk[10], chunk[11]]);
        let w3 = u32::from_le_bytes([chunk[12], chunk[13], chunk[14], chunk[15]]);
        crc = CRC32_SB16[15][(w0 & 0xff) as usize]
            ^ CRC32_SB16[14][((w0 >> 8) & 0xff) as usize]
            ^ CRC32_SB16[13][((w0 >> 16) & 0xff) as usize]
            ^ CRC32_SB16[12][(w0 >> 24) as usize]
            ^ CRC32_SB16[11][(w1 & 0xff) as usize]
            ^ CRC32_SB16[10][((w1 >> 8) & 0xff) as usize]
            ^ CRC32_SB16[9][((w1 >> 16) & 0xff) as usize]
            ^ CRC32_SB16[8][(w1 >> 24) as usize]
            ^ CRC32_SB16[7][(w2 & 0xff) as usize]
            ^ CRC32_SB16[6][((w2 >> 8) & 0xff) as usize]
            ^ CRC32_SB16[5][((w2 >> 16) & 0xff) as usize]
            ^ CRC32_SB16[4][(w2 >> 24) as usize]
            ^ CRC32_SB16[3][(w3 & 0xff) as usize]
            ^ CRC32_SB16[2][((w3 >> 8) & 0xff) as usize]
            ^ CRC32_SB16[1][((w3 >> 16) & 0xff) as usize]
            ^ CRC32_SB16[0][(w3 >> 24) as usize];
    }
    let mut chunks8 = chunks16.remainder().chunks_exact(8);
    for chunk in &mut chunks8 {
        let one = crc ^ u32::from_le_bytes([chunk[0], chunk[1], chunk[2], chunk[3]]);
        let two = u32::from_le_bytes([chunk[4], chunk[5], chunk[6], chunk[7]]);
        crc = CRC32_SB16[7][(one & 0xff) as usize]
            ^ CRC32_SB16[6][((one >> 8) & 0xff) as usize]
            ^ CRC32_SB16[5][((one >> 16) & 0xff) as usize]
            ^ CRC32_SB16[4][(one >> 24) as usize]
            ^ CRC32_SB16[3][(two & 0xff) as usize]
            ^ CRC32_SB16[2][((two >> 8) & 0xff) as usize]
            ^ CRC32_SB16[1][((two >> 16) & 0xff) as usize]
            ^ CRC32_SB16[0][(two >> 24) as usize];
    }
    for &b in chunks8.remainder() {
        crc = (crc >> 8) ^ CRC32_SB16[0][((crc ^ (b as u32)) & 0xff) as usize];
    }
    crc
}

/// Compute FIPS 180-4 SHA-256 digest as a 64-character lowercase hex string.
pub fn sha256_hex(data: &[u8]) -> String {
    let mut hash = Sha256::default();
    hash.update(data);
    hash.finish_hex()
}

/// Incremental SHA-256 over byte slices in input order.
pub struct Sha256 {
    state: [u32; 8],
    tail: [u8; 64],
    len: u64,
}

impl Default for Sha256 {
    fn default() -> Self {
        Self {
            state: [
                0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a, 0x510e527f,
                0x9b05688c, 0x1f83d9ab, 0x5be0cd19,
            ],
            tail: [0; 64],
            len: 0,
        }
    }
}

impl Sha256 {
    pub fn update(&mut self, mut bytes: &[u8]) {
        let used = (self.len % 64) as usize;
        self.len = self.len.wrapping_add(bytes.len() as u64);
        if used != 0 {
            let take = bytes.len().min(64 - used);
            self.tail[used..used + take].copy_from_slice(&bytes[..take]);
            if used + take < 64 {
                return;
            }
            sha256_block(&mut self.state, &self.tail);
            bytes = &bytes[take..];
        }
        let mut blocks = bytes.chunks_exact(64);
        for block in &mut blocks {
            let chunk: &[u8; 64] = block.try_into().expect("chunks_exact(64) guarantees len 64");
            sha256_block(&mut self.state, chunk);
        }
        let tail = blocks.remainder();
        self.tail[..tail.len()].copy_from_slice(tail);
    }

    pub fn finish_bytes(mut self) -> [u8; 32] {
        let used = (self.len % 64) as usize;
        self.tail[used..].fill(0);
        self.tail[used] = 0x80;
        if used >= 56 {
            sha256_block(&mut self.state, &self.tail);
            self.tail.fill(0);
        }
        self.tail[56..].copy_from_slice(&self.len.wrapping_mul(8).to_be_bytes());
        sha256_block(&mut self.state, &self.tail);
        let mut out = [0u8; 32];
        for (i, word) in self.state.iter().enumerate() {
            out[i * 4..(i + 1) * 4].copy_from_slice(&word.to_be_bytes());
        }
        out
    }

    pub fn finish_hex(self) -> String {
        let bytes = self.finish_bytes();
        let mut out = String::with_capacity(64);
        for b in bytes {
            let _ = write!(&mut out, "{b:02x}");
        }
        out
    }
}

#[inline(always)]
fn sha256_block(h: &mut [u32; 8], chunk: &[u8; 64]) {
    const K: [u32; 64] = [
        0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4,
        0xab1c5ed5, 0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe,
        0x9bdc06a7, 0xc19bf174, 0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f,
        0x4a7484aa, 0x5cb0a9dc, 0x76f988da, 0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7,
        0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967, 0x27b70a85, 0x2e1b2138, 0x4d2c6dfc,
        0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85, 0xa2bfe8a1, 0xa81a664b,
        0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070, 0x19a4c116,
        0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
        0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7,
        0xc67178f2,
    ];
    let mut w = [
        u32::from_be_bytes([chunk[0], chunk[1], chunk[2], chunk[3]]),
        u32::from_be_bytes([chunk[4], chunk[5], chunk[6], chunk[7]]),
        u32::from_be_bytes([chunk[8], chunk[9], chunk[10], chunk[11]]),
        u32::from_be_bytes([chunk[12], chunk[13], chunk[14], chunk[15]]),
        u32::from_be_bytes([chunk[16], chunk[17], chunk[18], chunk[19]]),
        u32::from_be_bytes([chunk[20], chunk[21], chunk[22], chunk[23]]),
        u32::from_be_bytes([chunk[24], chunk[25], chunk[26], chunk[27]]),
        u32::from_be_bytes([chunk[28], chunk[29], chunk[30], chunk[31]]),
        u32::from_be_bytes([chunk[32], chunk[33], chunk[34], chunk[35]]),
        u32::from_be_bytes([chunk[36], chunk[37], chunk[38], chunk[39]]),
        u32::from_be_bytes([chunk[40], chunk[41], chunk[42], chunk[43]]),
        u32::from_be_bytes([chunk[44], chunk[45], chunk[46], chunk[47]]),
        u32::from_be_bytes([chunk[48], chunk[49], chunk[50], chunk[51]]),
        u32::from_be_bytes([chunk[52], chunk[53], chunk[54], chunk[55]]),
        u32::from_be_bytes([chunk[56], chunk[57], chunk[58], chunk[59]]),
        u32::from_be_bytes([chunk[60], chunk[61], chunk[62], chunk[63]]),
    ];

    let mut a = h[0];
    let mut b = h[1];
    let mut c = h[2];
    let mut d = h[3];
    let mut e = h[4];
    let mut f = h[5];
    let mut g = h[6];
    let mut hh = h[7];

    macro_rules! round_w {
        ($i:expr, $wi:expr, $aa:ident, $bb:ident, $cc:ident, $dd:ident, $ee:ident, $ff:ident, $gg:ident, $hh:ident) => {{
            let s1 = $ee.rotate_right(6) ^ $ee.rotate_right(11) ^ $ee.rotate_right(25);
            let ch = ($ee & $ff) ^ ((!$ee) & $gg);
            let t1 = $hh.wrapping_add(s1).wrapping_add(ch).wrapping_add(K[$i]).wrapping_add($wi);
            let s0 = $aa.rotate_right(2) ^ $aa.rotate_right(13) ^ $aa.rotate_right(22);
            let maj = ($aa & $bb) ^ ($aa & $cc) ^ ($bb & $cc);
            let t2 = s0.wrapping_add(maj);
            $dd = $dd.wrapping_add(t1);
            $hh = t1.wrapping_add(t2);
        }};
    }

    round_w!(0, w[0], a, b, c, d, e, f, g, hh);
    round_w!(1, w[1], hh, a, b, c, d, e, f, g);
    round_w!(2, w[2], g, hh, a, b, c, d, e, f);
    round_w!(3, w[3], f, g, hh, a, b, c, d, e);
    round_w!(4, w[4], e, f, g, hh, a, b, c, d);
    round_w!(5, w[5], d, e, f, g, hh, a, b, c);
    round_w!(6, w[6], c, d, e, f, g, hh, a, b);
    round_w!(7, w[7], b, c, d, e, f, g, hh, a);
    round_w!(8, w[8], a, b, c, d, e, f, g, hh);
    round_w!(9, w[9], hh, a, b, c, d, e, f, g);
    round_w!(10, w[10], g, hh, a, b, c, d, e, f);
    round_w!(11, w[11], f, g, hh, a, b, c, d, e);
    round_w!(12, w[12], e, f, g, hh, a, b, c, d);
    round_w!(13, w[13], d, e, f, g, hh, a, b, c);
    round_w!(14, w[14], c, d, e, f, g, hh, a, b);
    round_w!(15, w[15], b, c, d, e, f, g, hh, a);

    macro_rules! msg_upd {
        ($i0:expr) => {{
            let w0 = w[$i0 & 15];
            let s0 = w[($i0 + 1) & 15].rotate_right(7)
                ^ w[($i0 + 1) & 15].rotate_right(18)
                ^ (w[($i0 + 1) & 15] >> 3);
            let s1 = w[($i0 + 14) & 15].rotate_right(17)
                ^ w[($i0 + 14) & 15].rotate_right(19)
                ^ (w[($i0 + 14) & 15] >> 10);
            let nw = w0.wrapping_add(s0).wrapping_add(w[($i0 + 9) & 15]).wrapping_add(s1);
            w[$i0 & 15] = nw;
            nw
        }};
    }

    for base in [16usize, 32, 48] {
        let w0 = msg_upd!(base);
        round_w!(base, w0, a, b, c, d, e, f, g, hh);
        let w1 = msg_upd!(base + 1);
        round_w!(base + 1, w1, hh, a, b, c, d, e, f, g);
        let w2 = msg_upd!(base + 2);
        round_w!(base + 2, w2, g, hh, a, b, c, d, e, f);
        let w3 = msg_upd!(base + 3);
        round_w!(base + 3, w3, f, g, hh, a, b, c, d, e);
        let w4 = msg_upd!(base + 4);
        round_w!(base + 4, w4, e, f, g, hh, a, b, c, d);
        let w5 = msg_upd!(base + 5);
        round_w!(base + 5, w5, d, e, f, g, hh, a, b, c);
        let w6 = msg_upd!(base + 6);
        round_w!(base + 6, w6, c, d, e, f, g, hh, a, b);
        let w7 = msg_upd!(base + 7);
        round_w!(base + 7, w7, b, c, d, e, f, g, hh, a);
        let w8 = msg_upd!(base + 8);
        round_w!(base + 8, w8, a, b, c, d, e, f, g, hh);
        let w9 = msg_upd!(base + 9);
        round_w!(base + 9, w9, hh, a, b, c, d, e, f, g);
        let w10 = msg_upd!(base + 10);
        round_w!(base + 10, w10, g, hh, a, b, c, d, e, f);
        let w11 = msg_upd!(base + 11);
        round_w!(base + 11, w11, f, g, hh, a, b, c, d, e);
        let w12 = msg_upd!(base + 12);
        round_w!(base + 12, w12, e, f, g, hh, a, b, c, d);
        let w13 = msg_upd!(base + 13);
        round_w!(base + 13, w13, d, e, f, g, hh, a, b, c);
        let w14 = msg_upd!(base + 14);
        round_w!(base + 14, w14, c, d, e, f, g, hh, a, b);
        let w15 = msg_upd!(base + 15);
        round_w!(base + 15, w15, b, c, d, e, f, g, hh, a);
    }

    h[0] = h[0].wrapping_add(a);
    h[1] = h[1].wrapping_add(b);
    h[2] = h[2].wrapping_add(c);
    h[3] = h[3].wrapping_add(d);
    h[4] = h[4].wrapping_add(e);
    h[5] = h[5].wrapping_add(f);
    h[6] = h[6].wrapping_add(g);
    h[7] = h[7].wrapping_add(hh);
}

// ============================================================================
// RFC 1951 DEFLATE Constants & Inflate
// ============================================================================

const LEN_BASE: [u16; 29] = [
    3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31, 35, 43, 51, 59, 67, 83, 99, 115,
    131, 163, 195, 227, 258,
];

const LEN_EXTRA: [u8; 29] = [
    0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0,
];

const DIST_BASE: [u16; 30] = [
    1, 2, 3, 4, 5, 7, 9, 13, 17, 25, 33, 49, 65, 97, 129, 193, 257, 385, 513, 769, 1025, 1537,
    2049, 3073, 4097, 6145, 8193, 12289, 16385, 24577,
];

const DIST_EXTRA: [u8; 30] = [
    0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12,
    13, 13,
];

const CL_ORDER: [usize; 19] = [
    16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15,
];

#[inline]
fn reverse_bits(val: u32, len: u8) -> u32 {
    if len == 0 {
        0
    } else {
        ((val as u16).reverse_bits() as u32) >> (16 - len)
    }
}

struct BitReader<'a> {
    input: &'a [u8],
    byte_pos: usize,
    bit_buf: u64,
    bit_cnt: u8,
}

impl<'a> BitReader<'a> {
    #[inline]
    fn new(input: &'a [u8]) -> Self {
        Self {
            input,
            byte_pos: 0,
            bit_buf: 0,
            bit_cnt: 0,
        }
    }

    #[inline]
    fn refill(&mut self) {
        while self.bit_cnt <= 32 && self.byte_pos + 4 <= self.input.len() {
            let w = u32::from_le_bytes([
                self.input[self.byte_pos],
                self.input[self.byte_pos + 1],
                self.input[self.byte_pos + 2],
                self.input[self.byte_pos + 3],
            ]);
            self.bit_buf |= (w as u64) << self.bit_cnt;
            self.bit_cnt += 32;
            self.byte_pos += 4;
        }
        while self.bit_cnt <= 56 && self.byte_pos < self.input.len() {
            self.bit_buf |= (self.input[self.byte_pos] as u64) << self.bit_cnt;
            self.bit_cnt += 8;
            self.byte_pos += 1;
        }
    }

    #[inline]
    fn read_bits(&mut self, n: u8) -> Result<u32, String> {
        if n == 0 {
            return Ok(0);
        }
        self.refill();
        if self.bit_cnt < n {
            return Err("unexpected EOF in DEFLATE bitstream".to_string());
        }
        let mask = (1u64 << n) - 1;
        let val = (self.bit_buf & mask) as u32;
        self.bit_buf >>= n;
        self.bit_cnt -= n;
        Ok(val)
    }

    /// Peek up to `n` (`<= 15`) bits LSB-first without advancing, zero-padding past EOF
    /// and returning `(bits, available_bits)`.
    #[inline]
    fn peek_bits(&mut self, n: usize) -> (usize, u8) {
        if n == 0 {
            return (0, self.bit_cnt);
        }
        if self.bit_cnt < (n as u8) {
            self.refill();
        }
        if self.bit_cnt == 0 {
            return (0, 0);
        }
        let mask = (1usize << n) - 1;
        ((self.bit_buf as usize) & mask, self.bit_cnt)
    }

    #[inline]
    fn advance_bits(&mut self, n: u8) {
        self.bit_buf >>= n;
        self.bit_cnt -= n;
    }

    #[inline]
    fn align_to_byte(&mut self) {
        let rem = self.bit_cnt & 7;
        if rem != 0 {
            self.bit_buf >>= rem;
            self.bit_cnt -= rem;
        }
        let buffered_bytes = (self.bit_cnt >> 3) as usize;
        self.byte_pos -= buffered_bytes;
        self.bit_buf = 0;
        self.bit_cnt = 0;
    }

    #[inline]
    fn read_aligned_u16(&mut self) -> Result<u16, String> {
        debug_assert_eq!(self.bit_cnt, 0);
        if self.byte_pos + 2 > self.input.len() {
            return Err("unexpected EOF reading stored block header".to_string());
        }
        let v = u16::from_le_bytes([self.input[self.byte_pos], self.input[self.byte_pos + 1]]);
        self.byte_pos += 2;
        Ok(v)
    }
}

struct HuffmanTable {
    max_bits: usize,
    /// Packed `((code_len as u16) << 9) | (symbol as u16)`. `0` indicates invalid/unassigned.
    table: Vec<u16>,
}

impl HuffmanTable {
    fn from_lengths(lengths: &[u8]) -> Result<Self, String> {
        let mut bl_count = [0u32; 16];
        let mut max_bits = 0usize;
        for &l in lengths {
            if (l as usize) > 15 {
                return Err("Huffman code length exceeds 15".to_string());
            }
            if l > 0 {
                bl_count[l as usize] += 1;
                if (l as usize) > max_bits {
                    max_bits = l as usize;
                }
            }
        }
        if max_bits == 0 {
            return Ok(Self {
                max_bits: 0,
                table: vec![0],
            });
        }

        let mut code = 0u32;
        let mut next_code = [0u32; 16];
        for bits in 1..=15 {
            code = (code + bl_count[bits - 1]) << 1;
            if code + bl_count[bits] > (1u32 << bits) {
                return Err("oversubscribed canonical Huffman tree".to_string());
            }
            next_code[bits] = code;
        }

        let size = 1usize << max_bits;
        let mut table = vec![0u16; size];
        for (sym, &len) in lengths.iter().enumerate() {
            if len == 0 {
                continue;
            }
            let c = next_code[len as usize];
            next_code[len as usize] += 1;
            let rev = reverse_bits(c, len) as usize;
            let entry = ((len as u16) << 9) | (sym as u16);
            let step = 1usize << (len as usize);
            let mut idx = rev;
            while idx < size {
                table[idx] = entry;
                idx += step;
            }
        }

        Ok(Self { max_bits, table })
    }

    fn fixed_lit_len() -> Self {
        let mut lens = [0u8; 288];
        let mut i = 0;
        while i <= 143 {
            lens[i] = 8;
            i += 1;
        }
        while i <= 255 {
            lens[i] = 9;
            i += 1;
        }
        while i <= 279 {
            lens[i] = 7;
            i += 1;
        }
        while i <= 287 {
            lens[i] = 8;
            i += 1;
        }
        Self::from_lengths(&lens).expect("valid RFC 1951 fixed literal/length table")
    }

    fn fixed_dist() -> Self {
        let lens = [5u8; 32];
        Self::from_lengths(&lens).expect("valid RFC 1951 fixed distance table")
    }

    #[inline]
    fn decode(&self, reader: &mut BitReader<'_>) -> Result<u16, String> {
        if self.max_bits == 0 {
            return Err("attempted to decode symbol from empty Huffman tree".to_string());
        }
        let (peek, avail) = reader.peek_bits(self.max_bits);
        let entry = self.table[peek];
        let len = (entry >> 9) as u8;
        if len == 0 || len > avail {
            return Err("invalid Huffman code or truncated DEFLATE stream".to_string());
        }
        reader.advance_bits(len);
        Ok(entry & 0x01ff)
    }
}

fn decode_huffman_until(
    reader: &mut BitReader<'_>,
    lit_table: &HuffmanTable,
    dist_table: &HuffmanTable,
    out: &mut Vec<u8>,
    limit: usize,
) -> Result<bool, String> {
    while out.len() < limit {
        let sym = lit_table.decode(reader)?;
        if sym < 256 {
            out.push(sym as u8);
        } else if sym == 256 {
            return Ok(true);
        } else if sym <= 285 {
            let l_idx = (sym - 257) as usize;
            let extra_bits = LEN_EXTRA[l_idx];
            let extra = if extra_bits > 0 {
                reader.read_bits(extra_bits)? as usize
            } else {
                0
            };
            let length = (LEN_BASE[l_idx] as usize) + extra;

            let dist_sym = dist_table.decode(reader)? as usize;
            if dist_sym >= 30 {
                return Err(format!("invalid DEFLATE distance symbol {}", dist_sym));
            }
            let d_extra_bits = DIST_EXTRA[dist_sym];
            let d_extra = if d_extra_bits > 0 {
                reader.read_bits(d_extra_bits)? as usize
            } else {
                0
            };
            let dist = (DIST_BASE[dist_sym] as usize) + d_extra;
            if dist == 0 || dist > out.len() {
                return Err(format!(
                    "LZ77 distance {} exceeds output history {}",
                    dist,
                    out.len()
                ));
            }

            let start = out.len() - dist;
            if dist >= length {
                out.extend_from_within(start..start + length);
            } else if dist == 1 {
                out.resize(out.len() + length, out[start]);
            } else {
                // Each copy extends the known periodic prefix. Even an overlapping
                // 258-byte match takes at most eight non-overlapping copies.
                out.reserve(length);
                let mut remaining = length;
                while remaining > 0 {
                    let n = remaining.min(out.len() - start);
                    out.extend_from_within(start..start + n);
                    remaining -= n;
                }
            }
        } else {
            return Err(format!("invalid DEFLATE literal/length symbol {}", sym));
        }
    }
    Ok(false)
}

fn dynamic_tables(reader: &mut BitReader<'_>) -> Result<(HuffmanTable, HuffmanTable), String> {
    let hlit = (reader.read_bits(5)? as usize) + 257;
    let hdist = (reader.read_bits(5)? as usize) + 1;
    let hclen = (reader.read_bits(4)? as usize) + 4;
    if hlit > 286 || hdist > 30 {
        // Note: RFC 1951 allows up to 286 lit/len codes (286..287 unused if coded as 0)
        if hlit > 288 || hdist > 32 {
            return Err("invalid HLIT/HDIST in dynamic DEFLATE header".to_string());
        }
    }

    let mut cl_lens = [0u8; 19];
    for i in 0..hclen {
        cl_lens[CL_ORDER[i]] = reader.read_bits(3)? as u8;
    }
    let cl_table = HuffmanTable::from_lengths(&cl_lens)?;

    let total_codes = hlit + hdist;
    let mut combined = Vec::with_capacity(total_codes);
    while combined.len() < total_codes {
        let sym = cl_table.decode(reader)?;
        match sym {
            0..=15 => combined.push(sym as u8),
            16 => {
                let prev = *combined.last().ok_or_else(|| {
                    "DEFLATE RLE code 16 at start of code-length table".to_string()
                })?;
                let repeat = (reader.read_bits(2)? as usize) + 3;
                if combined.len() + repeat > total_codes {
                    return Err("DEFLATE code-length RLE 16 overflow".to_string());
                }
                combined.resize(combined.len() + repeat, prev);
            }
            17 => {
                let repeat = (reader.read_bits(3)? as usize) + 3;
                if combined.len() + repeat > total_codes {
                    return Err("DEFLATE code-length RLE 17 overflow".to_string());
                }
                combined.resize(combined.len() + repeat, 0);
            }
            18 => {
                let repeat = (reader.read_bits(7)? as usize) + 11;
                if combined.len() + repeat > total_codes {
                    return Err("DEFLATE code-length RLE 18 overflow".to_string());
                }
                combined.resize(combined.len() + repeat, 0);
            }
            _ => {
                return Err(format!("invalid code-length symbol {}", sym));
            }
        }
    }

    if combined[256] == 0 {
        return Err("dynamic DEFLATE block missing end-of-block symbol 256".to_string());
    }
    let lit_table = HuffmanTable::from_lengths(&combined[..hlit])?;
    let dist_table = HuffmanTable::from_lengths(&combined[hlit..])?;
    Ok((lit_table, dist_table))
}

/// Inflate a raw RFC 1951 DEFLATE stream, returning `(decompressed_bytes, bytes_consumed)`
/// aligned to the next byte boundary after the `BFINAL=1` block.
pub fn inflate_raw(input: &[u8]) -> Result<(Vec<u8>, usize), String> {
    let mut reader = BitReader::new(input);
    let mut out = Vec::with_capacity(input.len().saturating_mul(2).max(64));
    let mut fixed_tables: Option<(HuffmanTable, HuffmanTable)> = None;

    loop {
        let bfinal = reader.read_bits(1)?;
        let btype = reader.read_bits(2)?;

        match btype {
            0b00 => {
                reader.align_to_byte();
                let len = reader.read_aligned_u16()?;
                let nlen = reader.read_aligned_u16()?;
                if len != !nlen {
                    return Err(format!(
                        "DEFLATE stored block LEN/NLEN mismatch ({:#06x} vs {:#06x})",
                        len, nlen
                    ));
                }
                let n = len as usize;
                if reader.byte_pos + n > reader.input.len() {
                    return Err("unexpected EOF inside DEFLATE stored block payload".to_string());
                }
                out.extend_from_slice(&reader.input[reader.byte_pos..reader.byte_pos + n]);
                reader.byte_pos += n;
            }
            0b01 => {
                let (lit_table, dist_table) = fixed_tables
                    .get_or_insert_with(|| (HuffmanTable::fixed_lit_len(), HuffmanTable::fixed_dist()));
                decode_huffman_until(&mut reader, lit_table, dist_table, &mut out, usize::MAX)?;
            }
            0b10 => {
                let (lit_table, dist_table) = dynamic_tables(&mut reader)?;
                decode_huffman_until(&mut reader, &lit_table, &dist_table, &mut out, usize::MAX)?;
            }
            _ => {
                return Err("reserved DEFLATE block type BTYPE=11".to_string());
            }
        }

        if bfinal == 1 {
            reader.align_to_byte();
            break;
        }
    }

    Ok((out, reader.byte_pos))
}

// ============================================================================
// RFC 1952 GZIP + Parallel Samtools BGZF Decompressor & Compressor
// ============================================================================

#[derive(Clone, Copy)]
struct BgzfBlockSlice {
    block_start: usize,
    deflate_start: usize,
    block_len: usize,
}

/// Fast `O(blocks)` structural scan checking whether `data` consists solely of valid
/// Samtools `BGZF` blocks (`1f 8b 08`, `FEXTRA` with `BC` subfield of length 2).
fn scan_bgzf_blocks(data: &[u8]) -> Option<Vec<BgzfBlockSlice>> {
    if data.is_empty() {
        return None;
    }
    let mut blocks = Vec::new();
    let mut pos = 0usize;
    while pos < data.len() {
        if pos + 12 > data.len() {
            return None;
        }
        if data[pos] != 0x1f || data[pos + 1] != 0x8b || data[pos + 2] != 0x08 {
            return None;
        }
        let flg = data[pos + 3];
        if (flg & 0x04) == 0 || (flg & 0xe0) != 0 {
            return None;
        }
        let xlen = u16::from_le_bytes([data[pos + 10], data[pos + 11]]) as usize;
        let extra_start = pos + 12;
        let extra_end = extra_start + xlen;
        if extra_end > data.len() {
            return None;
        }

        let mut bsize_opt: Option<usize> = None;
        let mut sub_pos = extra_start;
        while sub_pos + 4 <= extra_end {
            let si1 = data[sub_pos];
            let si2 = data[sub_pos + 1];
            let slen = u16::from_le_bytes([data[sub_pos + 2], data[sub_pos + 3]]) as usize;
            sub_pos += 4;
            if sub_pos + slen > extra_end {
                return None;
            }
            if si1 == b'B' && si2 == b'C' && slen == 2 {
                let bsize = u16::from_le_bytes([data[sub_pos], data[sub_pos + 1]]) as usize;
                bsize_opt = Some(bsize + 1);
            }
            sub_pos += slen;
        }
        if sub_pos != extra_end {
            return None;
        }
        let block_len = bsize_opt?;
        if pos + block_len > data.len() {
            return None;
        }

        let mut hdr_end = extra_end;
        if (flg & 0x08) != 0 {
            while hdr_end < pos + block_len && data[hdr_end] != 0 {
                hdr_end += 1;
            }
            hdr_end += 1;
        }
        if (flg & 0x10) != 0 {
            while hdr_end < pos + block_len && data[hdr_end] != 0 {
                hdr_end += 1;
            }
            hdr_end += 1;
        }
        if (flg & 0x02) != 0 {
            hdr_end += 2;
        }
        if hdr_end + 8 > pos + block_len {
            return None;
        }

        blocks.push(BgzfBlockSlice {
            block_start: pos,
            deflate_start: hdr_end,
            block_len,
        });
        pos += block_len;
    }

    if blocks.is_empty() {
        None
    } else {
        Some(blocks)
    }
}

fn decode_members(
    data: &[u8],
    blocks: &[BgzfBlockSlice],
    threads: usize,
) -> Result<Vec<Vec<u8>>, String> {
    let decoded: Vec<Result<Vec<u8>, String>> =
        par_map_ordered(blocks, threads.max(1), |blk| {
            let block_end = blk.block_start + blk.block_len;
            let trailer_pos = block_end - 8;
            let deflate_slice = &data[blk.deflate_start..trailer_pos];
            let (raw, consumed) = inflate_raw(deflate_slice)?;
            if consumed != deflate_slice.len() {
                return Err(format!(
                    "BGZF block at offset {} trailing bytes ({} != {})",
                    blk.block_start,
                    consumed,
                    deflate_slice.len()
                ));
            }
            let exp_crc = u32::from_le_bytes([
                data[trailer_pos],
                data[trailer_pos + 1],
                data[trailer_pos + 2],
                data[trailer_pos + 3],
            ]);
            let exp_isize = u32::from_le_bytes([
                data[trailer_pos + 4],
                data[trailer_pos + 5],
                data[trailer_pos + 6],
                data[trailer_pos + 7],
            ]);
            let got_crc = crc32(&raw);
            if got_crc != exp_crc {
                return Err(format!(
                    "BGZF block CRC32 mismatch at offset {} (got {:#010x}, expected {:#010x})",
                    blk.block_start, got_crc, exp_crc
                ));
            }
            if (raw.len() as u32) != exp_isize {
                return Err(format!(
                    "BGZF block ISIZE mismatch at offset {} (got {}, expected {})",
                    blk.block_start,
                    raw.len() as u32,
                    exp_isize
                ));
            }
            Ok(raw)
        });
    decoded.into_iter().collect()
}

/// Decompress RFC 1952 single/multi-member GZIP, parallel Samtools `BGZF`, or plain uncompressed
/// slices in order in bounded memory batches, passing each contiguous decompressed chunk to `f`.
pub fn for_each_decompressed_chunk<F>(
    data: &[u8],
    threads: usize,
    batch_blocks: usize,
    mut f: F,
) -> Result<(), String>
where
    F: FnMut(&[u8]) -> Result<(), String>,
{
    if data.is_empty() {
        return Ok(());
    }
    if data.len() >= 2 && data[0] == 0x1f && data[1] == 0x8b {
        if let Some(blocks) = scan_bgzf_blocks(data) {
            let step = batch_blocks.max(1);
            for batch in blocks.chunks(step) {
                let members = decode_members(data, batch, threads)?;
                let total_len: usize = members.iter().map(|m| m.len()).sum();
                let mut joined = Vec::with_capacity(total_len);
                for m in members {
                    joined.extend_from_slice(&m);
                }
                if !joined.is_empty() {
                    f(&joined)?;
                }
            }
            return Ok(());
        }
        use std::io::Read as _;
        let mut reader = GzipReader::new(data);
        let mut buf = vec![0u8; 4 << 20];
        loop {
            let n = reader.read(&mut buf).map_err(|e| e.to_string())?;
            if n == 0 {
                break;
            }
            f(&buf[..n])?;
        }
        return Ok(());
    }
    for chunk in data.chunks(4 << 20) {
        f(chunk)?;
    }
    Ok(())
}

/// Decompress RFC 1952 single/multi-member GZIP or parallel Samtools `BGZF` streams.
/// Guarantees bitwise-identical output across thread counts (`t=1 == t=N`).
pub fn decompress_gz(data: &[u8], threads: usize) -> Result<Vec<u8>, String> {
    if data.is_empty() {
        return Ok(Vec::new());
    }
    if data.len() < 2 || data[0] != 0x1f || data[1] != 0x8b {
        return Err("invalid GZIP/BGZF magic header (expected 0x1f 0x8b)".to_string());
    }

    if let Some(blocks) = scan_bgzf_blocks(data) {
        return Ok(decode_members(data, &blocks, threads)?.concat());
    }

    // Fallback: sequential RFC 1952 single- or multi-member GZIP decompression
    let mut out = Vec::new();
    let mut pos = 0usize;
    while pos < data.len() {
        let member_start = pos;
        if pos + 10 > data.len() {
            return Err("truncated GZIP member header".to_string());
        }
        if data[pos] != 0x1f || data[pos + 1] != 0x8b {
            return Err(format!("invalid GZIP magic at byte offset {}", pos));
        }
        if data[pos + 2] != 0x08 {
            return Err(format!(
                "unsupported GZIP compression method {} (expected 8 = DEFLATE)",
                data[pos + 2]
            ));
        }
        let flg = data[pos + 3];
        if (flg & 0xe0) != 0 {
            return Err("reserved GZIP header flag bits set".to_string());
        }
        pos += 10;

        if (flg & 0x04) != 0 {
            if pos + 2 > data.len() {
                return Err("truncated GZIP FEXTRA length".to_string());
            }
            let xlen = u16::from_le_bytes([data[pos], data[pos + 1]]) as usize;
            pos += 2;
            if pos + xlen > data.len() {
                return Err("truncated GZIP FEXTRA payload".to_string());
            }
            pos += xlen;
        }
        if (flg & 0x08) != 0 {
            while pos < data.len() && data[pos] != 0 {
                pos += 1;
            }
            if pos >= data.len() {
                return Err("unterminated GZIP FNAME string".to_string());
            }
            pos += 1;
        }
        if (flg & 0x10) != 0 {
            while pos < data.len() && data[pos] != 0 {
                pos += 1;
            }
            if pos >= data.len() {
                return Err("unterminated GZIP FCOMMENT string".to_string());
            }
            pos += 1;
        }
        if (flg & 0x02) != 0 {
            if pos + 2 > data.len() {
                return Err("truncated GZIP FHCRC".to_string());
            }
            let expected_hcrc = u16::from_le_bytes([data[pos], data[pos + 1]]);
            let got_hcrc = (crc32(&data[member_start..pos]) & 0xffff) as u16;
            if got_hcrc != expected_hcrc {
                return Err("GZIP header CRC16 mismatch".to_string());
            }
            pos += 2;
        }

        let (member_out, consumed) = inflate_raw(&data[pos..])?;
        pos += consumed;
        if pos + 8 > data.len() {
            return Err("truncated GZIP 8-byte trailer".to_string());
        }
        let exp_crc =
            u32::from_le_bytes([data[pos], data[pos + 1], data[pos + 2], data[pos + 3]]);
        let exp_isize =
            u32::from_le_bytes([data[pos + 4], data[pos + 5], data[pos + 6], data[pos + 7]]);
        pos += 8;

        let got_crc = crc32(&member_out);
        if got_crc != exp_crc {
            return Err(format!(
                "GZIP CRC32 mismatch (got {:#010x}, expected {:#010x})",
                got_crc, exp_crc
            ));
        }
        if (member_out.len() as u32) != exp_isize {
            return Err(format!(
                "GZIP ISIZE mismatch (got {}, expected {})",
                member_out.len() as u32,
                exp_isize
            ));
        }
        out.extend_from_slice(&member_out);
    }

    Ok(out)
}

/// Summary metadata returned by [`inspect_gz`].
#[cfg(test)]
#[derive(Clone, Debug, PartialEq)]
pub struct BgzfInspection {
    pub is_bgzf: bool,
    pub has_bgzf_eof: bool,
    pub member_count: usize,
    pub compressed_bytes: usize,
    pub uncompressed_bytes: usize,
    pub ratio: f64,
    pub sha256: String,
}

/// Inspect a GZIP or Samtools `BGZF` payload, verifying integrity and returning
/// block/member counts, sizes, compression ratio, and uncompressed SHA-256.
#[cfg(test)]
pub fn inspect_gz(data: &[u8], threads: usize) -> Result<BgzfInspection, String> {
    if data.is_empty() {
        return Err("empty input file".to_string());
    }
    if data.len() < 2 || data[0] != 0x1f || data[1] != 0x8b {
        return Err("invalid GZIP/BGZF magic header".to_string());
    }

    let (is_bgzf, member_count) = if let Some(blocks) = scan_bgzf_blocks(data) {
        (true, blocks.len())
    } else {
        // Count standard multi-member GZIP members while validating
        let mut cnt = 0usize;
        let mut pos = 0usize;
        while pos < data.len() {
            if pos + 10 > data.len() || data[pos] != 0x1f || data[pos + 1] != 0x8b {
                return Err("corrupt GZIP member boundary".to_string());
            }
            let flg = data[pos + 3];
            pos += 10;
            if (flg & 0x04) != 0 {
                if pos + 2 > data.len() {
                    return Err("truncated GZIP FEXTRA".to_string());
                }
                let xlen = u16::from_le_bytes([data[pos], data[pos + 1]]) as usize;
                pos += 2 + xlen;
            }
            if (flg & 0x08) != 0 {
                while pos < data.len() && data[pos] != 0 {
                    pos += 1;
                }
                pos += 1;
            }
            if (flg & 0x10) != 0 {
                while pos < data.len() && data[pos] != 0 {
                    pos += 1;
                }
                pos += 1;
            }
            if (flg & 0x02) != 0 {
                pos += 2;
            }
            if pos > data.len() {
                return Err("truncated GZIP header".to_string());
            }
            let (_, consumed) = inflate_raw(&data[pos..])?;
            pos += consumed + 8;
            if pos > data.len() {
                return Err("truncated GZIP trailer".to_string());
            }
            cnt += 1;
        }
        (false, cnt)
    };

    let raw = decompress_gz(data, threads)?;
    let has_bgzf_eof = data.len() >= 28 && data[data.len() - 28..] == BGZF_EOF;
    let compressed_bytes = data.len();
    let uncompressed_bytes = raw.len();
    let ratio = if uncompressed_bytes == 0 {
        0.0
    } else {
        (compressed_bytes as f64) / (uncompressed_bytes as f64)
    };
    let sha256 = sha256_hex(&raw);

    Ok(BgzfInspection {
        is_bgzf,
        has_bgzf_eof,
        member_count,
        compressed_bytes,
        uncompressed_bytes,
        ratio,
        sha256,
    })
}

struct BitWriter {
    buf: Vec<u8>,
    bit_buf: u64,
    bit_cnt: u8,
}

impl BitWriter {
    #[inline]
    fn with_capacity(cap: usize) -> Self {
        Self {
            buf: Vec::with_capacity(cap),
            bit_buf: 0,
            bit_cnt: 0,
        }
    }

    #[inline]
    fn write_bits(&mut self, val: u32, n: u8) {
        self.bit_buf |= (val as u64) << self.bit_cnt;
        self.bit_cnt += n;
        while self.bit_cnt >= 8 {
            self.buf.push(self.bit_buf as u8);
            self.bit_buf >>= 8;
            self.bit_cnt -= 8;
        }
    }

    #[inline]
    fn write_huff(&mut self, code: u32, len: u8) {
        self.write_bits(reverse_bits(code, len), len);
    }

    #[inline]
    fn write_fixed_literal(&mut self, b: u8) {
        if b <= 143 {
            self.write_huff(0x30 + (b as u32), 8);
        } else {
            self.write_huff(0x190 + ((b - 144) as u32), 9);
        }
    }

    #[inline]
    fn write_fixed_match(&mut self, length: usize, dist: usize) {
        let l_idx = if length == 258 {
            28usize
        } else {
            let mut idx = 0usize;
            while idx + 1 < 28 && (LEN_BASE[idx + 1] as usize) <= length {
                idx += 1;
            }
            idx
        };
        let sym = 257 + l_idx;
        if sym <= 279 {
            self.write_huff((sym - 256) as u32, 7);
        } else {
            self.write_huff(0xc0 + ((sym - 280) as u32), 8);
        }
        let l_extra = LEN_EXTRA[l_idx];
        if l_extra > 0 {
            self.write_bits((length - (LEN_BASE[l_idx] as usize)) as u32, l_extra);
        }

        let mut d_idx = 0usize;
        while d_idx + 1 < 30 && (DIST_BASE[d_idx + 1] as usize) <= dist {
            d_idx += 1;
        }
        self.write_huff(d_idx as u32, 5);
        let d_extra = DIST_EXTRA[d_idx];
        if d_extra > 0 {
            self.write_bits((dist - (DIST_BASE[d_idx] as usize)) as u32, d_extra);
        }
    }

    #[inline]
    fn align_to_byte(&mut self) {
        if self.bit_cnt > 0 {
            self.buf.push(self.bit_buf as u8);
            self.bit_buf = 0;
            self.bit_cnt = 0;
        }
    }

    #[inline]
    fn finish(mut self) -> Vec<u8> {
        self.align_to_byte();
        self.buf
    }
}

#[inline]
fn hash4(chunk: &[u8], pos: usize) -> usize {
    let w = u32::from_le_bytes([
        chunk[pos],
        chunk[pos + 1],
        chunk[pos + 2],
        chunk[pos + 3],
    ]);
    (w.wrapping_mul(0x1e35_a7bd) >> 17) as usize // 15-bit hash (0..32768)
}

#[inline]
fn len_code_idx(length: usize) -> usize {
    if length == 258 {
        28
    } else {
        let mut idx = 0usize;
        while idx + 1 < 28 && (LEN_BASE[idx + 1] as usize) <= length {
            idx += 1;
        }
        idx
    }
}

#[inline]
fn dist_code_idx(dist: usize) -> usize {
    let mut d_idx = 0usize;
    while d_idx + 1 < 30 && (DIST_BASE[d_idx + 1] as usize) <= dist {
        d_idx += 1;
    }
    d_idx
}

/// Build an exact length-limited (`<= max_bits`) complete Huffman code-length array (`sum 2^-L == 1`).
fn compute_limited_code_lengths(freqs: &[u32], max_bits: u8) -> Vec<u8> {
    let mut lens = vec![0u8; freqs.len()];
    let mut active: Vec<(u64, usize)> = freqs
        .iter()
        .enumerate()
        .filter_map(|(sym, &f)| if f > 0 { Some((f as u64, sym)) } else { None })
        .collect();

    if active.is_empty() {
        return lens;
    }
    if active.len() == 1 {
        let s0 = active[0].1;
        let s1 = if s0 == 0 { 1 } else { 0 };
        lens[s0] = 1;
        if s1 < lens.len() {
            lens[s1] = 1;
        }
        return lens;
    }

    active.sort_unstable_by(|a, b| a.0.cmp(&b.0).then_with(|| a.1.cmp(&b.1)));
    let n = active.len();

    // Build standard binary Huffman tree over `n` sorted leaves (`0..n`) + `n - 1` internal nodes (`n..2*n-1`)
    let total_nodes = 2 * n - 1;
    let mut parent = vec![usize::MAX; total_nodes];
    let mut int_weights = Vec::with_capacity(n - 1);
    let mut leaf_idx = 0usize;
    let mut int_idx = 0usize;

    for next_internal in n..total_nodes {
        let pick = |li: &mut usize, ii: &mut usize, iw: &[u64]| -> (u64, usize) {
            let use_leaf = if *li < n && *ii < iw.len() {
                active[*li].0 <= iw[*ii]
            } else {
                *li < n
            };
            if use_leaf {
                let w = active[*li].0;
                let id = *li;
                *li += 1;
                (w, id)
            } else {
                let w = iw[*ii];
                let id = n + *ii;
                *ii += 1;
                (w, id)
            }
        };
        let (w1, c1) = pick(&mut leaf_idx, &mut int_idx, &int_weights);
        let (w2, c2) = pick(&mut leaf_idx, &mut int_idx, &int_weights);
        parent[c1] = next_internal;
        parent[c2] = next_internal;
        int_weights.push(w1 + w2);
    }

    let mut node_depth = vec![0u8; total_nodes];
    for id in (0..total_nodes - 1).rev() {
        node_depth[id] = node_depth[parent[id]].saturating_add(1);
    }

    let mut depths: Vec<u8> = (0..n).map(|i| node_depth[i].max(1)).collect();
    if depths.iter().any(|&d| d > max_bits) {
        let m = max_bits as u32;
        let target = 1u32 << m;
        for d in &mut depths {
            if *d > max_bits {
                *d = max_bits;
            }
        }
        let mut kraft: u32 = depths.iter().map(|&d| 1u32 << (m - (d as u32))).sum();

        // Demote least-frequent symbols with depth < max_bits until kraft <= target
        while kraft > target {
            if let Some(pos) = (0..n)
                .filter(|&i| depths[i] < max_bits)
                .max_by_key(|&i| depths[i])
            {
                depths[pos] += 1;
                kraft -= 1u32 << (m - (depths[pos] as u32));
            } else {
                break;
            }
        }

        // Promote most-frequent symbols where 2^(m - d) <= (target - kraft) until kraft == target
        while kraft < target {
            let rem = target - kraft;
            let mut progressed = false;
            for i in (0..n).rev() {
                if depths[i] > 1 {
                    let delta = 1u32 << (m - (depths[i] as u32));
                    if delta <= rem {
                        depths[i] -= 1;
                        kraft += delta;
                        progressed = true;
                        if kraft == target {
                            break;
                        }
                    }
                }
            }
            if !progressed {
                break;
            }
        }
    }

    for (i, &(_, sym)) in active.iter().enumerate() {
        lens[sym] = depths[i];
    }
    lens
}

fn lengths_to_reversed_codes(lengths: &[u8]) -> Vec<u16> {
    let mut bl_count = [0u32; 16];
    for &l in lengths {
        if l > 0 {
            bl_count[l as usize] += 1;
        }
    }
    let mut code = 0u32;
    let mut next_code = [0u32; 16];
    for bits in 1..=15 {
        code = (code + bl_count[bits - 1]) << 1;
        next_code[bits] = code;
    }
    let mut out = vec![0u16; lengths.len()];
    for (sym, &len) in lengths.iter().enumerate() {
        if len > 0 {
            let c = next_code[len as usize];
            next_code[len as usize] += 1;
            out[sym] = reverse_bits(c, len) as u16;
        }
    }
    out
}

/// RLE-compress `combined` (`lit_lens[..hlit] ++ dist_lens[..hdist]`) into RFC 1951 code-length symbols `(sym 0..=18, extra_val, extra_bits)`.
fn encode_cl_rle(combined: &[u8]) -> (Vec<(u8, u8, u8)>, [u32; 19]) {
    let mut seq = Vec::with_capacity(combined.len());
    let mut freqs = [0u32; 19];
    let mut i = 0usize;
    while i < combined.len() {
        let v = combined[i];
        let mut run = 1usize;
        while i + run < combined.len() && combined[i + run] == v {
            run += 1;
        }
        i += run;
        if v == 0 {
            while run >= 11 {
                let take = run.min(138);
                seq.push((18u8, (take - 11) as u8, 7u8));
                freqs[18] += 1;
                run -= take;
            }
            if run >= 3 {
                seq.push((17u8, (run - 3) as u8, 3u8));
                freqs[17] += 1;
                run = 0;
            }
            while run > 0 {
                seq.push((0u8, 0u8, 0u8));
                freqs[0] += 1;
                run -= 1;
            }
        } else {
            seq.push((v, 0u8, 0u8));
            freqs[v as usize] += 1;
            run -= 1;
            while run >= 3 {
                let take = run.min(6);
                seq.push((16u8, (take - 3) as u8, 2u8));
                freqs[16] += 1;
                run -= take;
            }
            while run > 0 {
                seq.push((v, 0u8, 0u8));
                freqs[v as usize] += 1;
                run -= 1;
            }
        }
    }
    (seq, freqs)
}

#[inline]
fn extend_match_safe(chunk: &[u8], cpos: usize, pos: usize, start_len: usize, max_len: usize) -> usize {
    let mut l = start_len;
    while l + 8 <= max_len {
        let a = u64::from_le_bytes([
            chunk[cpos + l],
            chunk[cpos + l + 1],
            chunk[cpos + l + 2],
            chunk[cpos + l + 3],
            chunk[cpos + l + 4],
            chunk[cpos + l + 5],
            chunk[cpos + l + 6],
            chunk[cpos + l + 7],
        ]);
        let b = u64::from_le_bytes([
            chunk[pos + l],
            chunk[pos + l + 1],
            chunk[pos + l + 2],
            chunk[pos + l + 3],
            chunk[pos + l + 4],
            chunk[pos + l + 5],
            chunk[pos + l + 6],
            chunk[pos + l + 7],
        ]);
        let diff = a ^ b;
        if diff != 0 {
            return l + ((diff.trailing_zeros() >> 3) as usize);
        }
        l += 8;
    }
    while l < max_len && chunk[cpos + l] == chunk[pos + l] {
        l += 1;
    }
    l
}

fn deflate_chunk_bgzf(chunk: &[u8]) -> Vec<u8> {
    let deflate = deflate_dynamic_fixed_or_stored(chunk);
    let bsize = (18 + deflate.len() + 8 - 1) as u16;
    let crc = crc32(chunk);
    let isize_val = chunk.len() as u32;

    let mut block = Vec::with_capacity(18 + deflate.len() + 8);
    block.extend_from_slice(&[
        0x1f,
        0x8b,
        0x08,
        0x04,
        0x00,
        0x00,
        0x00,
        0x00,
        0x00,
        0xff,
        0x06,
        0x00,
        b'B',
        b'C',
        0x02,
        0x00,
        (bsize & 0xff) as u8,
        (bsize >> 8) as u8,
    ]);
    block.extend_from_slice(&deflate);
    block.extend_from_slice(&crc.to_le_bytes());
    block.extend_from_slice(&isize_val.to_le_bytes());
    block
}

/// Token encoding:
/// - Literal (`dist == 0`): `token = literal_byte as u32`
/// - Match   (`dist >= 1`): `token = ((dist as u32) << 16) | (length as u32)` (`length in 3..=258`)
fn deflate_dynamic_fixed_or_stored(chunk: &[u8]) -> Vec<u8> {
    if chunk.len() >= 4 {
        let mut tokens: Vec<u32> = Vec::with_capacity(chunk.len() / 2 + 16);
        let mut lit_freqs = [0u32; 286];
        let mut dist_freqs = [0u32; 30];

        let mut head = vec![u16::MAX; 32_768];
        let mut prev = vec![u16::MAX; chunk.len()];
        let mut pos = 0usize;

        while pos < chunk.len() {
            if pos + 4 <= chunk.len() {
                let h = hash4(chunk, pos);
                let mut cand = head[h];
                head[h] = pos as u16;
                prev[pos] = cand;

                let max_len = 258usize.min(chunk.len() - pos);
                let mut best_len = 0usize;
                let mut best_dist = 0usize;
                let mut steps = 0usize;

                while cand != u16::MAX && steps < 24 {
                    let cpos = cand as usize;
                    let dist = pos - cpos;
                    if dist == 0 || dist > 32_768 {
                        break;
                    }
                    if chunk[cpos + best_len] == chunk[pos + best_len]
                        && chunk[cpos..cpos + 4] == chunk[pos..pos + 4]
                    {
                        let l = extend_match_safe(chunk, cpos, pos, 4, max_len);
                        if l > best_len {
                            best_len = l;
                            best_dist = dist;
                            if l >= 128 || l == max_len {
                                break;
                            }
                        }
                    }
                    cand = prev[cpos];
                    steps += 1;
                }

                if best_len >= 4 {
                    let l_idx = len_code_idx(best_len);
                    let d_idx = dist_code_idx(best_dist);
                    lit_freqs[257 + l_idx] += 1;
                    dist_freqs[d_idx] += 1;
                    tokens.push(((best_dist as u32) << 16) | (best_len as u32));

                    let end = pos + best_len;
                    pos += 1;
                    if best_len <= 32 {
                        while pos < end {
                            if pos + 4 <= chunk.len() {
                                let hh = hash4(chunk, pos);
                                prev[pos] = head[hh];
                                head[hh] = pos as u16;
                            }
                            pos += 1;
                        }
                    } else {
                        // Anchor tail of long matches without hashing every interior byte
                        let tail = (end - 2).max(pos);
                        pos = tail;
                        while pos < end {
                            if pos + 4 <= chunk.len() {
                                let hh = hash4(chunk, pos);
                                prev[pos] = head[hh];
                                head[hh] = pos as u16;
                            }
                            pos += 1;
                        }
                    }
                    continue;
                }
            }

            let b = chunk[pos];
            lit_freqs[b as usize] += 1;
            tokens.push(b as u32);
            pos += 1;
        }
        lit_freqs[256] = 1; // End-of-block

        // Estimate Fixed Huffman bit length
        let mut fixed_bits: usize = 3 + 7; // BFINAL+BTYPE + EOB(256)
        for (sym, &freq) in lit_freqs.iter().enumerate().take(256) {
            let f = freq as usize;
            if f > 0 {
                fixed_bits += f * if sym <= 143 { 8 } else { 9 };
            }
        }
        for l_idx in 0..29 {
            let f = lit_freqs[257 + l_idx] as usize;
            if f > 0 {
                let hbits = if 257 + l_idx <= 279 { 7 } else { 8 };
                fixed_bits += f * (hbits + (LEN_EXTRA[l_idx] as usize));
            }
        }
        for d_idx in 0..30 {
            let f = dist_freqs[d_idx] as usize;
            if f > 0 {
                fixed_bits += f * (5 + (DIST_EXTRA[d_idx] as usize));
            }
        }

        // Build Canonical Dynamic Huffman trees (`chunk.len() >= 96` amortizes header overhead)
        let mut dyn_candidate: Option<Vec<u8>> = None;
        if chunk.len() >= 96 {
            if dist_freqs.iter().all(|&f| f == 0) {
                dist_freqs[0] = 1;
            }
            let lit_lens = compute_limited_code_lengths(&lit_freqs, 15);
            let dist_lens = compute_limited_code_lengths(&dist_freqs, 15);

            let mut hlit = 286usize;
            while hlit > 257 && lit_lens[hlit - 1] == 0 {
                hlit -= 1;
            }
            let mut hdist = 30usize;
            while hdist > 1 && dist_lens[hdist - 1] == 0 {
                hdist -= 1;
            }

            let mut combined = Vec::with_capacity(hlit + hdist);
            combined.extend_from_slice(&lit_lens[..hlit]);
            combined.extend_from_slice(&dist_lens[..hdist]);

            let (cl_rle, cl_freqs) = encode_cl_rle(&combined);
            let cl_lens = compute_limited_code_lengths(&cl_freqs, 7);

            let mut hclen = 19usize;
            while hclen > 4 && cl_lens[CL_ORDER[hclen - 1]] == 0 {
                hclen -= 1;
            }

            let mut dyn_bits: usize = 3 + 5 + 5 + 4 + hclen * 3;
            for &(sym, _, ebits) in &cl_rle {
                dyn_bits += (cl_lens[sym as usize] as usize) + (ebits as usize);
            }
            for sym in 0..286 {
                let f = lit_freqs[sym] as usize;
                if f > 0 {
                    let extra = if sym >= 257 {
                        LEN_EXTRA[sym - 257] as usize
                    } else {
                        0
                    };
                    dyn_bits += f * ((lit_lens[sym] as usize) + extra);
                }
            }
            for d_idx in 0..30 {
                let f = dist_freqs[d_idx] as usize;
                if f > 0 && tokens.iter().any(|&t| (t >> 16) != 0) {
                    dyn_bits += f * ((dist_lens[d_idx] as usize) + (DIST_EXTRA[d_idx] as usize));
                }
            }

            if dyn_bits < fixed_bits {
                let lit_codes = lengths_to_reversed_codes(&lit_lens);
                let dist_codes = lengths_to_reversed_codes(&dist_lens);
                let cl_codes = lengths_to_reversed_codes(&cl_lens);

                let mut writer = BitWriter::with_capacity((dyn_bits + 15) / 8);
                writer.write_bits(1, 1); // BFINAL = 1
                writer.write_bits(0b10, 2); // BTYPE = 10 (Dynamic Huffman)
                writer.write_bits((hlit - 257) as u32, 5);
                writer.write_bits((hdist - 1) as u32, 5);
                writer.write_bits((hclen - 4) as u32, 4);
                for i in 0..hclen {
                    writer.write_bits(cl_lens[CL_ORDER[i]] as u32, 3);
                }
                for &(sym, eval, ebits) in &cl_rle {
                    writer.write_bits(cl_codes[sym as usize] as u32, cl_lens[sym as usize]);
                    if ebits > 0 {
                        writer.write_bits(eval as u32, ebits);
                    }
                }
                for &tok in &tokens {
                    let dist = (tok >> 16) as usize;
                    if dist == 0 {
                        let b = (tok & 0xff) as usize;
                        writer.write_bits(lit_codes[b] as u32, lit_lens[b]);
                    } else {
                        let length = (tok & 0xffff) as usize;
                        let l_idx = len_code_idx(length);
                        let l_sym = 257 + l_idx;
                        writer.write_bits(lit_codes[l_sym] as u32, lit_lens[l_sym]);
                        let l_extra = LEN_EXTRA[l_idx];
                        if l_extra > 0 {
                            writer.write_bits((length - (LEN_BASE[l_idx] as usize)) as u32, l_extra);
                        }
                        let d_idx = dist_code_idx(dist);
                        writer.write_bits(dist_codes[d_idx] as u32, dist_lens[d_idx]);
                        let d_extra = DIST_EXTRA[d_idx];
                        if d_extra > 0 {
                            writer.write_bits((dist - (DIST_BASE[d_idx] as usize)) as u32, d_extra);
                        }
                    }
                }
                writer.write_bits(lit_codes[256] as u32, lit_lens[256]);
                dyn_candidate = Some(writer.finish());
            }
        }

        let compressed = match dyn_candidate {
            Some(buf) => buf,
            None => {
                let mut writer = BitWriter::with_capacity((fixed_bits + 15) / 8);
                writer.write_bits(1, 1);
                writer.write_bits(0b01, 2);
                for &tok in &tokens {
                    let dist = (tok >> 16) as usize;
                    if dist == 0 {
                        writer.write_fixed_literal((tok & 0xff) as u8);
                    } else {
                        writer.write_fixed_match((tok & 0xffff) as usize, dist);
                    }
                }
                writer.write_huff(0, 7);
                writer.finish()
            }
        };

        if compressed.len() < chunk.len() && compressed.len() <= 65_000 {
            return compressed;
        }
    }

    // Stored uncompressed block fallback (BFINAL=1, BTYPE=00)
    let len = chunk.len() as u16;
    let nlen = !len;
    let mut stored = Vec::with_capacity(5 + chunk.len());
    stored.push(0x01);
    stored.extend_from_slice(&len.to_le_bytes());
    stored.extend_from_slice(&nlen.to_le_bytes());
    stored.extend_from_slice(chunk);
    stored
}

/// Emit a single RFC 1951 DEFLATE block (`chunk.len() <= 65_535`) into `writer`
/// using Dynamic Huffman, Fixed Huffman, or Stored uncompressed block encoding.
#[cfg(test)]
fn deflate_chunk_into_writer(chunk: &[u8], bfinal: bool, writer: &mut BitWriter) {
    let bfinal_bit = u32::from(bfinal);
    if chunk.len() >= 4 && chunk.len() <= 65_000 {
        let mut tokens: Vec<u32> = Vec::with_capacity(chunk.len() / 2 + 16);
        let mut lit_freqs = [0u32; 286];
        let mut dist_freqs = [0u32; 30];

        let mut head = vec![u16::MAX; 32_768];
        let mut prev = vec![u16::MAX; chunk.len()];
        let mut pos = 0usize;

        while pos < chunk.len() {
            if pos + 4 <= chunk.len() {
                let h = hash4(chunk, pos);
                let mut cand = head[h];
                head[h] = pos as u16;
                prev[pos] = cand;

                let max_len = 258usize.min(chunk.len() - pos);
                let mut best_len = 0usize;
                let mut best_dist = 0usize;
                let mut steps = 0usize;

                while cand != u16::MAX && steps < 24 {
                    let cpos = cand as usize;
                    let dist = pos - cpos;
                    if dist == 0 || dist > 32_768 {
                        break;
                    }
                    if chunk[cpos + best_len] == chunk[pos + best_len]
                        && chunk[cpos..cpos + 4] == chunk[pos..pos + 4]
                    {
                        let l = extend_match_safe(chunk, cpos, pos, 4, max_len);
                        if l > best_len {
                            best_len = l;
                            best_dist = dist;
                            if l >= 128 || l == max_len {
                                break;
                            }
                        }
                    }
                    cand = prev[cpos];
                    steps += 1;
                }

                if best_len >= 4 {
                    let l_idx = len_code_idx(best_len);
                    let d_idx = dist_code_idx(best_dist);
                    lit_freqs[257 + l_idx] += 1;
                    dist_freqs[d_idx] += 1;
                    tokens.push(((best_dist as u32) << 16) | (best_len as u32));

                    let end = pos + best_len;
                    pos += 1;
                    if best_len <= 32 {
                        while pos < end {
                            if pos + 4 <= chunk.len() {
                                let hh = hash4(chunk, pos);
                                prev[pos] = head[hh];
                                head[hh] = pos as u16;
                            }
                            pos += 1;
                        }
                    } else {
                        let tail = (end - 2).max(pos);
                        pos = tail;
                        while pos < end {
                            if pos + 4 <= chunk.len() {
                                let hh = hash4(chunk, pos);
                                prev[pos] = head[hh];
                                head[hh] = pos as u16;
                            }
                            pos += 1;
                        }
                    }
                    continue;
                }
            }

            let b = chunk[pos];
            lit_freqs[b as usize] += 1;
            tokens.push(b as u32);
            pos += 1;
        }
        lit_freqs[256] = 1;

        let mut fixed_bits: usize = 3 + 7;
        for (sym, &freq) in lit_freqs.iter().enumerate().take(256) {
            let f = freq as usize;
            if f > 0 {
                fixed_bits += f * if sym <= 143 { 8 } else { 9 };
            }
        }
        for l_idx in 0..29 {
            let f = lit_freqs[257 + l_idx] as usize;
            if f > 0 {
                let hbits = if 257 + l_idx <= 279 { 7 } else { 8 };
                fixed_bits += f * (hbits + (LEN_EXTRA[l_idx] as usize));
            }
        }
        for d_idx in 0..30 {
            let f = dist_freqs[d_idx] as usize;
            if f > 0 {
                fixed_bits += f * (5 + (DIST_EXTRA[d_idx] as usize));
            }
        }

        let stored_bits = ((writer.bit_cnt as usize + 3 + 7) & !7) - (writer.bit_cnt as usize)
            + (4 + chunk.len()) * 8;
        let has_matches = tokens.iter().any(|&t| (t >> 16) != 0);

        if chunk.len() >= 96 {
            if dist_freqs.iter().all(|&f| f == 0) {
                dist_freqs[0] = 1;
            }
            let lit_lens = compute_limited_code_lengths(&lit_freqs, 15);
            let dist_lens = compute_limited_code_lengths(&dist_freqs, 15);

            let mut hlit = 286usize;
            while hlit > 257 && lit_lens[hlit - 1] == 0 {
                hlit -= 1;
            }
            let mut hdist = 30usize;
            while hdist > 1 && dist_lens[hdist - 1] == 0 {
                hdist -= 1;
            }

            let mut combined = Vec::with_capacity(hlit + hdist);
            combined.extend_from_slice(&lit_lens[..hlit]);
            combined.extend_from_slice(&dist_lens[..hdist]);

            let (cl_rle, cl_freqs) = encode_cl_rle(&combined);
            let cl_lens = compute_limited_code_lengths(&cl_freqs, 7);

            let mut hclen = 19usize;
            while hclen > 4 && cl_lens[CL_ORDER[hclen - 1]] == 0 {
                hclen -= 1;
            }

            let mut dyn_bits: usize = 3 + 5 + 5 + 4 + hclen * 3;
            for &(sym, _, ebits) in &cl_rle {
                dyn_bits += (cl_lens[sym as usize] as usize) + (ebits as usize);
            }
            for sym in 0..286 {
                let f = lit_freqs[sym] as usize;
                if f > 0 {
                    let extra = if sym >= 257 {
                        LEN_EXTRA[sym - 257] as usize
                    } else {
                        0
                    };
                    dyn_bits += f * ((lit_lens[sym] as usize) + extra);
                }
            }
            if has_matches {
                for d_idx in 0..30 {
                    let f = dist_freqs[d_idx] as usize;
                    if f > 0 {
                        dyn_bits += f * ((dist_lens[d_idx] as usize) + (DIST_EXTRA[d_idx] as usize));
                    }
                }
            }

            if dyn_bits < fixed_bits && dyn_bits < stored_bits {
                let lit_codes = lengths_to_reversed_codes(&lit_lens);
                let dist_codes = lengths_to_reversed_codes(&dist_lens);
                let cl_codes = lengths_to_reversed_codes(&cl_lens);

                writer.write_bits(bfinal_bit, 1);
                writer.write_bits(0b10, 2);
                writer.write_bits((hlit - 257) as u32, 5);
                writer.write_bits((hdist - 1) as u32, 5);
                writer.write_bits((hclen - 4) as u32, 4);
                for i in 0..hclen {
                    writer.write_bits(cl_lens[CL_ORDER[i]] as u32, 3);
                }
                for &(sym, eval, ebits) in &cl_rle {
                    writer.write_bits(cl_codes[sym as usize] as u32, cl_lens[sym as usize]);
                    if ebits > 0 {
                        writer.write_bits(eval as u32, ebits);
                    }
                }
                for &tok in &tokens {
                    let dist = (tok >> 16) as usize;
                    if dist == 0 {
                        let b = (tok & 0xff) as usize;
                        writer.write_bits(lit_codes[b] as u32, lit_lens[b]);
                    } else {
                        let length = (tok & 0xffff) as usize;
                        let l_idx = len_code_idx(length);
                        let l_sym = 257 + l_idx;
                        writer.write_bits(lit_codes[l_sym] as u32, lit_lens[l_sym]);
                        let l_extra = LEN_EXTRA[l_idx];
                        if l_extra > 0 {
                            writer.write_bits((length - (LEN_BASE[l_idx] as usize)) as u32, l_extra);
                        }
                        let d_idx = dist_code_idx(dist);
                        writer.write_bits(dist_codes[d_idx] as u32, dist_lens[d_idx]);
                        let d_extra = DIST_EXTRA[d_idx];
                        if d_extra > 0 {
                            writer.write_bits((dist - (DIST_BASE[d_idx] as usize)) as u32, d_extra);
                        }
                    }
                }
                writer.write_bits(lit_codes[256] as u32, lit_lens[256]);
                return;
            }
        }

        if fixed_bits < stored_bits {
            writer.write_bits(bfinal_bit, 1);
            writer.write_bits(0b01, 2);
            for &tok in &tokens {
                let dist = (tok >> 16) as usize;
                if dist == 0 {
                    writer.write_fixed_literal((tok & 0xff) as u8);
                } else {
                    writer.write_fixed_match((tok & 0xffff) as usize, dist);
                }
            }
            writer.write_huff(0, 7);
            return;
        }
    }

    // Stored uncompressed block fallback (BTYPE=00)
    writer.write_bits(bfinal_bit, 1);
    writer.write_bits(0b00, 2);
    writer.align_to_byte();
    let len = chunk.len() as u16;
    let nlen = !len;
    writer.buf.extend_from_slice(&len.to_le_bytes());
    writer.buf.extend_from_slice(&nlen.to_le_bytes());
    writer.buf.extend_from_slice(chunk);
}

/// Compress arbitrary-length `data` into a raw RFC 1951 DEFLATE stream (used by RFC 1950 Zlib).
#[cfg(test)]
pub(crate) fn deflate_raw(data: &[u8]) -> Vec<u8> {
    if data.is_empty() {
        return vec![0x03, 0x00];
    }
    if data.len() <= BGZF_CHUNK_SIZE {
        return deflate_dynamic_fixed_or_stored(data);
    }
    let mut writer = BitWriter::with_capacity(data.len() / 2 + 64);
    let num_chunks = data.len().div_ceil(BGZF_CHUNK_SIZE);
    for (idx, chunk) in data.chunks(BGZF_CHUNK_SIZE).enumerate() {
        deflate_chunk_into_writer(chunk, idx + 1 == num_chunks, &mut writer);
    }
    writer.finish()
}

/// Compress `data` into deterministic Samtools `BGZF` format across `threads` OS threads,
/// splitting into 61,440-byte blocks and appending the canonical 28-byte Samtools EOF marker.
/// Guarantees bitwise-identical output across thread counts (`t=1 == t=N`).
pub fn compress_bgzf(data: &[u8], threads: usize) -> Vec<u8> {
    if data.is_empty() {
        return BGZF_EOF.to_vec();
    }
    let chunk_slices: Vec<&[u8]> = data.chunks(BGZF_CHUNK_SIZE).collect();
    let encoded_blocks =
        par_map_ordered(&chunk_slices, threads.max(1), |chunk| deflate_chunk_bgzf(chunk));

    let total_bytes: usize = encoded_blocks.iter().map(|b| b.len()).sum::<usize>() + BGZF_EOF.len();
    let mut out = Vec::with_capacity(total_bytes);
    for blk in encoded_blocks {
        out.extend_from_slice(&blk);
    }
    out.extend_from_slice(&BGZF_EOF);
    out
}


/// Standard SAMv1 BAI `reg2bin(beg, end)` calculation for `[beg, end)` 0-based coordinates.
/// Safely returns root bin `0` when coordinates reach or exceed the `2^29` (`536.87 Mbp`) BAI ceiling
/// so `BAM v1` 16-bit `bin` fields never overflow `u16` on large chromosomes (`>512 Mbp`).
#[inline]
pub fn reg2bin(beg: i32, mut end: i32) -> u16 {
    if beg < 0 {
        return 4680;
    }
    if end <= beg {
        end = beg.saturating_add(1);
    }
    let b = beg as i64;
    let e = (end as i64) - 1;
    if e >= (1i64 << 29) {
        return 0;
    }
    if (b >> 14) == (e >> 14) {
        return (((1 << 15) - 1) / 7 + (b >> 14)) as u16;
    }
    if (b >> 17) == (e >> 17) {
        return (((1 << 12) - 1) / 7 + (b >> 17)) as u16;
    }
    if (b >> 20) == (e >> 20) {
        return (((1 << 9) - 1) / 7 + (b >> 20)) as u16;
    }
    if (b >> 23) == (e >> 23) {
        return (((1 << 6) - 1) / 7 + (b >> 23)) as u16;
    }
    if (b >> 26) == (e >> 26) {
        return (1 + (b >> 26)) as u16;
    }
    0
}


#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn incremental_sha256_matches_fips_vectors_and_padding_boundaries() {
        for (input, expected) in [
            ("", "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"),
            ("abc", "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"),
            (
                "abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq",
                "248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1",
            ),
        ] {
            for n in [1, 7, 64] {
                let mut hash = Sha256::default();
                for part in input.as_bytes().chunks(n) {
                    hash.update(part);
                }
                assert_eq!(hash.finish_hex(), expected);
            }
        }
        let input = vec![b'a'; 1_000_000];
        let mut hash = Sha256::default();
        for part in input.chunks(113) {
            hash.update(part);
        }
        assert_eq!(
            hash.finish_hex(),
            "cdc76e5c9914fb9281a1c7e284d73e67f1809a48a497200e046d39ccc7112cd0"
        );
    }

    #[test]
    fn crc32_matches_ieee_802_3_vector_and_slicing_by_16_alignments_0_to_257() {
        fn crc32_bitwise_ref(data: &[u8]) -> u32 {
            let mut crc = 0xffff_ffffu32;
            for &b in data {
                crc ^= u32::from(b);
                for _ in 0..8 {
                    crc = (crc >> 1) ^ if crc & 1 == 1 { 0xedb8_8320 } else { 0 };
                }
            }
            !crc
        }

        assert_eq!(crc32(b""), 0x0000_0000);
        assert_eq!(crc32(b"123456789"), 0xcbf4_3926);
        assert_eq!(crc32(&[0u8; 32]), 0x190a_55ad);
        assert_eq!(crc32(&[0xffu8; 32]), 0xff6c_ab0b);
        let seq_0_31: Vec<u8> = (0u8..32).collect();
        assert_eq!(crc32(&seq_0_31), 0x9126_7e8a);

        // Independent IEEE polynomial reference, without production lookup tables.
        let mut arena = vec![0u8; 300];
        let mut state = 0x243f_6a88_85a3_08d3u64;
        for slot in &mut arena {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            *slot = (state & 0xff) as u8;
        }
        for offset in 0..16usize {
            for len in 0..=257usize {
                let slice = &arena[offset..offset + len];
                assert_eq!(
                    crc32(slice),
                    crc32_bitwise_ref(slice),
                    "CRC32 SB16 mismatch at offset={offset} len={len}"
                );
            }
        }
    }

    #[test]
    fn decompresses_real_python_gzip_dynamic_huffman_and_concat_members() {
        // Real Python `gzip.compress(..., compresslevel=9)` dynamic-Huffman payload
        // (`BTYPE=2`, 2,424 uncompressed bytes -> 236 compressed bytes with FNAME="bio.fq").
        let py_gz_dynamic: &[u8] = &[
            0x1f, 0x8b, 0x08, 0x08, 0x67, 0x5f, 0x32, 0x68, 0x02, 0xff, 0x62, 0x69, 0x6f, 0x2e,
            0x66, 0x71, 0x00, 0xad, 0x96, 0xbb, 0x0a, 0x02, 0x31, 0x10, 0x45, 0xfb, 0x7c, 0x85,
            0xbd, 0x4d, 0x66, 0xb2, 0xcf, 0x42, 0xd8, 0x10, 0x25, 0xd8, 0x4a, 0x7a, 0xb1, 0xb0,
            0x13, 0xff, 0xbf, 0x94, 0x25, 0x88, 0xa6, 0xca, 0xdc, 0x49, 0x16, 0xa6, 0xbd, 0x07,
            0x72, 0xcf, 0x6c, 0xb2, 0xdd, 0x2e, 0xfe, 0x7c, 0xb7, 0xd6, 0xd2, 0xe1, 0xf5, 0x78,
            0x3f, 0x4f, 0x64, 0x7c, 0x88, 0x69, 0x9f, 0x14, 0x83, 0xdf, 0xc7, 0xa7, 0x10, 0xff,
            0xc7, 0x1c, 0xcd, 0xb5, 0xf2, 0x99, 0xed, 0x9b, 0xca, 0x39, 0x95, 0xab, 0xa9, 0xc2,
            0xe4, 0x32, 0xdd, 0xe5, 0x74, 0x27, 0x4a, 0x07, 0x08, 0x25, 0x65, 0xc8, 0x14, 0x2b,
            0xa6, 0x80, 0xa4, 0x92, 0x36, 0x4a, 0x7b, 0x68, 0x24, 0x96, 0xd4, 0x09, 0xe9, 0xa9,
            0x03, 0xb9, 0xa4, 0xcf, 0x92, 0x1e, 0x2b, 0x94, 0x5f, 0xda, 0x22, 0xed, 0x0b, 0x32,
            0x79, 0x45, 0x7a, 0x41, 0x4d, 0x26, 0x8b, 0x9e, 0xbf, 0xc6, 0x64, 0x22, 0x74, 0x5f,
            0x5a, 0x4c, 0x26, 0xd6, 0xec, 0x4d, 0xab, 0xc9, 0xe4, 0xb4, 0xfb, 0xd3, 0xc3, 0x64,
            0x1a, 0x24, 0x3d, 0x4a, 0x4d, 0xa6, 0x51, 0xda, 0x17, 0x62, 0x32, 0x4d, 0x48, 0x2f,
            0xb0, 0xc9, 0x33, 0x7a, 0xfe, 0x2a, 0x93, 0x17, 0xcd, 0xff, 0x4a, 0x6d, 0xf2, 0xaa,
            0xd9, 0x9b, 0x56, 0x93, 0xd9, 0x6a, 0xf7, 0xa7, 0x87, 0xc9, 0x2c, 0x7a, 0x0f, 0x48,
            0x4d, 0x66, 0xf1, 0x3b, 0x00, 0x31, 0x99, 0xa1, 0xfb, 0x1f, 0x35, 0x99, 0xe1, 0x7b,
            0x1f, 0x31, 0xf9, 0x03, 0x1a, 0xcb, 0x26, 0x95, 0x78, 0x09, 0x00, 0x00,
        ];
        assert_eq!((py_gz_dynamic[17] & 0b110) >> 1, 0b10);

        let dec = decompress_gz(py_gz_dynamic, 4).expect("decompress Python dynamic Huffman gzip");
        let text = std::str::from_utf8(&dec).expect("UTF-8 FASTQ payload");
        assert!(text.starts_with("@READ_0001 lane=1\nACGTACGTTGCATGCA"));
        assert!(text.contains("IIIIIIIIIIIIIIII"));
        assert_eq!(dec.len(), 2424);

        // Multi-member concatenated standard GZIP fallback test
        let mut concat_gz = Vec::new();
        concat_gz.extend_from_slice(py_gz_dynamic);
        concat_gz.extend_from_slice(py_gz_dynamic);
        let dec2 = decompress_gz(&concat_gz, 4).expect("multi-member GZIP");
        assert_eq!(dec2.len(), dec.len() * 2);
        assert_eq!(&dec2[..dec.len()], &dec[..]);
        assert_eq!(&dec2[dec.len()..], &dec[..]);

        let info = inspect_gz(&concat_gz, 2).expect("inspect multi-member gzip");
        assert!(!info.is_bgzf);
        assert_eq!(info.member_count, 2);
        assert_eq!(info.uncompressed_bytes, dec2.len());
    }


    #[test]
    fn parallel_bgzf_multiblock_roundtrip_and_eof_determinism() {
        // Generate > 180 KB biological FASTQ payload (> 3 BGZF blocks)
        let mut fastq = Vec::with_capacity(200_000);
        let motif = b"ACGTACGTNNTTCCAAGGCTGATCGATCGATCGATCGATCGTAGCTAGCTAGCTAG";
        for i in 0..1600usize {
            let hdr = format!("@SIM_READ_{:06} lane=1 tile={}\n", i, (i % 12) + 1);
            fastq.extend_from_slice(hdr.as_bytes());
            fastq.extend_from_slice(motif);
            fastq.extend_from_slice(motif);
            fastq.push(b'\n');
            fastq.extend_from_slice(b"+\n");
            fastq.resize(fastq.len() + motif.len() * 2, b'I');
            fastq.push(b'\n');
        }
        assert!(fastq.len() > 180_000);

        let c1 = compress_bgzf(&fastq, 1);
        let c8 = compress_bgzf(&fastq, 8);
        assert_eq!(c1, c8, "compress_bgzf must be bitwise deterministic (t=1 == t=8)");
        assert!(c1.len() < fastq.len(), "expected real LZ77 + Huffman compression");
        assert_eq!(
            &c1[c1.len() - 28..],
            &BGZF_EOF,
            "missing canonical 28-byte Samtools BGZF EOF trailer"
        );

        let info = inspect_gz(&c1, 4).expect("inspect BGZF");
        assert!(info.is_bgzf);
        assert!(info.has_bgzf_eof);
        assert!(info.member_count >= 4); // >= 3 data blocks + 1 EOF block

        let d1 = decompress_gz(&c1, 1).expect("decompress t=1");
        let d8 = decompress_gz(&c1, 8).expect("decompress t=8");
        assert_eq!(d1, d8, "decompress_gz must be bitwise deterministic (t=1 == t=8)");
        assert_eq!(d1, fastq);

        // Also test incompressible pseudo-random chunk stored-block fallback
        let mut prng = 0x9e37_79b9_7f4a_7c15u64;
        let mut random_bytes = vec![0u8; 70_000];
        for b in &mut random_bytes {
            prng ^= prng << 13;
            prng ^= prng >> 7;
            prng ^= prng << 17;
            *b = (prng & 0xff) as u8;
        }
        let cr = compress_bgzf(&random_bytes, 4);
        let dr = decompress_gz(&cr, 4).expect("stored fallback roundtrip");
        assert_eq!(dr, random_bytes);
    }

}
