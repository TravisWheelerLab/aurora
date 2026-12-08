//! Low level byte decoding helpers for BPAF version 1: an in-memory cursor for decoded block and
//! tail contents, streaming helpers for reading block/tail headers, and the CRC-32 used by the
//! format.

use crate::formats::bpaf::data::BPAFError;
use crate::uleb;
use std::io::{self, Read};

const fn make_crc_table() -> [u32; 256] {
    let mut table = [0u32; 256];
    let mut i = 0;
    while i < 256 {
        let mut c = i as u32;
        let mut k = 0;
        while k < 8 {
            c = if c & 1 != 0 {
                0xEDB8_8320 ^ (c >> 1)
            } else {
                c >> 1
            };
            k += 1;
        }
        table[i] = c;
        i += 1;
    }
    table
}

const CRC_TABLE: [u32; 256] = make_crc_table();

/// Incremental CRC-32 (gzip/PNG variant, polynomial 0xEDB88320, reflected).
#[derive(Clone, Copy)]
pub(super) struct Crc32(u32);

impl Crc32 {
    pub fn new() -> Self {
        Self(0xFFFF_FFFF)
    }

    pub fn update(&mut self, data: &[u8]) {
        let mut c = self.0;
        for &b in data {
            c = CRC_TABLE[((c ^ b as u32) & 0xFF) as usize] ^ (c >> 8);
        }
        self.0 = c;
    }

    pub fn finish(self) -> u32 {
        self.0 ^ 0xFFFF_FFFF
    }
}

#[cfg(test)]
pub(super) fn crc32(data: &[u8]) -> u32 {
    let mut crc = Crc32::new();
    crc.update(data);
    crc.finish()
}

/// Wraps a reader, computing the CRC-32 of and counting every byte read through it.
pub(super) struct CrcReader<'a, R: Read> {
    inner: &'a mut R,
    crc: Crc32,
    bytes_read: u64,
}

impl<'a, R: Read> CrcReader<'a, R> {
    pub fn new(inner: &'a mut R) -> Self {
        Self {
            inner,
            crc: Crc32::new(),
            bytes_read: 0,
        }
    }

    pub fn bytes_read(&self) -> u64 {
        self.bytes_read
    }

    pub fn read_u8(&mut self) -> Result<u8, BPAFError> {
        let mut b = [0u8; 1];
        self.read_exact(&mut b)?;
        Ok(b[0])
    }

    /// Read a ULEB128 value of at most 64 bits.
    pub fn read_uleb(&mut self) -> Result<u64, BPAFError> {
        let mut result: u64 = 0;
        for i in 0..10 {
            let b = self.read_u8()?;
            if i == 9 && b > 1 {
                return Err(BPAFError::InvalidULEB(result).into());
            }
            result |= ((b & 0x7F) as u64) << (7 * i);
            if b & 0x80 == 0 {
                return Ok(result);
            }
        }
        Err(BPAFError::InvalidULEB(result).into())
    }

    /// Finish, returning the CRC of every byte read so far.
    pub fn finish(self) -> (u32, u64) {
        (self.crc.finish(), self.bytes_read)
    }
}

impl<R: Read> Read for CrcReader<'_, R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let n = self.inner.read(buf)?;
        self.crc.update(&buf[..n]);
        self.bytes_read += n as u64;
        Ok(n)
    }
}

/// Decode a stored (possibly compressed) payload of a block or the tail into its raw bytes.
pub(super) fn decode_payload(
    codec: u8,
    stored: Vec<u8>,
    raw_len: u64,
    what: &'static str,
) -> Result<Vec<u8>, BPAFError> {
    match codec {
        0 => {
            if stored.len() as u64 != raw_len {
                return Err(BPAFError::Malformed(format!(
                    "{what}: codec 0 requires stored_len ({}) to equal raw_len ({raw_len})",
                    stored.len()
                )));
            }
            Ok(stored)
        }
        1 => {
            let decoder = zstd::stream::read::Decoder::with_buffer(&stored[..])
                .map_err(|e| BPAFError::Decompression(what, e))?
                .single_frame();
            let mut raw = Vec::with_capacity(raw_len.min(1 << 24) as usize);
            decoder
                .take(raw_len.saturating_add(1))
                .read_to_end(&mut raw)
                .map_err(|e| BPAFError::Decompression(what, e))?;
            if raw.len() as u64 != raw_len {
                return Err(BPAFError::Malformed(format!(
                    "{what}: decompressed to {} bytes, expected raw_len {raw_len}",
                    raw.len()
                )));
            }
            Ok(raw)
        }
        other => Err(BPAFError::UnknownCodec(what, other)),
    }
}

// The helpers below follow the version 0 reader's style: data is an in-memory byte slice and
// the caller tracks an explicit `byte_offset`.

/// Parse `NUM` consecutive ULEBs, returning them with the number of bytes taken (as in the
/// version 0 reader).
pub(super) fn parse_ulebs<const NUM: usize>(
    data: &mut impl Iterator<Item = u8>,
) -> Result<([u64; NUM], usize), BPAFError> {
    let mut ulebs = [0u64; NUM];
    let mut byte_offset = 0;

    for i in 0..ulebs.len() {
        let (val, bytes_taken) =
            uleb::decode_next_uleb(data).map_err(|e| BPAFError::InvalidULEB(e.0))?;
        ulebs[i] = val;
        byte_offset += bytes_taken;
    }

    Ok((ulebs, byte_offset))
}

/// Read one ULEB from `data` at `byte_offset`, advancing it.
pub(super) fn read_uleb(data: &[u8], byte_offset: &mut usize) -> Result<u64, BPAFError> {
    let rest = data.get(*byte_offset..).unwrap_or(&[]);
    let ([val], bytes_taken) = parse_ulebs(&mut rest.iter().copied())?;
    *byte_offset += bytes_taken;
    Ok(val)
}

/// Read a ULEB used as a count or size in memory.
pub(super) fn read_uleb_usize(data: &[u8], byte_offset: &mut usize) -> Result<usize, BPAFError> {
    Ok(usize::try_from(read_uleb(data, byte_offset)?)?)
}

/// Read a ZigZag-mapped ULEB.
pub(super) fn read_zigzag(data: &[u8], byte_offset: &mut usize) -> Result<i64, BPAFError> {
    Ok(uleb::zig_zag_decode(read_uleb(data, byte_offset)?))
}

/// Take `n` bytes from `data` at `byte_offset`, advancing it.
pub(super) fn read_bytes<'a>(
    data: &'a [u8],
    byte_offset: &mut usize,
    n: usize,
) -> Result<&'a [u8], BPAFError> {
    let end = byte_offset.saturating_add(n);
    let bytes = data.get(*byte_offset..end).ok_or(BPAFError::InvalidField(
        n as u64,
        data.len().saturating_sub(*byte_offset) as u64,
    ))?;
    *byte_offset = end;
    Ok(bytes)
}

/// Read a `string` (§1): a ULEB byte count followed by UTF-8.
pub(super) fn read_string(data: &[u8], byte_offset: &mut usize) -> Result<String, BPAFError> {
    let len = read_uleb_usize(data, byte_offset)?;
    let bytes = read_bytes(data, byte_offset, len)?;
    Ok(String::from_utf8(bytes.to_vec())?)
}

/// Read one ULEB-length-prefixed entry (a record: `uleb(reclen), body[reclen]`).
pub(super) fn read_uleb_entry<'a>(
    data: &'a [u8],
    byte_offset: &mut usize,
) -> Result<&'a [u8], BPAFError> {
    let size = read_uleb_usize(data, byte_offset)?;
    read_bytes(data, byte_offset, size)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn crc32_check_value() {
        // Standard CRC-32 check value.
        assert_eq!(crc32(b"123456789"), 0xCBF4_3926);
        assert_eq!(crc32(b""), 0);
    }

    #[test]
    fn offset_helpers() {
        let data = [0x05, b'h', b'e', b'l', b'l', b'o', 0x03, 0x80];
        let mut offset = 0;
        assert_eq!(read_string(&data, &mut offset).unwrap(), "hello");
        assert_eq!(read_zigzag(&data, &mut offset).unwrap(), -2);
        assert_eq!(offset, 7);
        // Truncated ULEB.
        assert!(read_uleb(&data, &mut offset).is_err());
        let mut past_end = 100;
        assert!(read_uleb(&data, &mut past_end).is_err());

        let max = [0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0x01];
        let mut r: &[u8] = &max;
        assert_eq!(CrcReader::new(&mut r).read_uleb().unwrap(), u64::MAX);
        let too_big = [0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0x02];
        let mut r: &[u8] = &too_big;
        assert!(CrcReader::new(&mut r).read_uleb().is_err());
    }
}
