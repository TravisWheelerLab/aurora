//! Minimal BPAF version 1 writer used only to build test files. It writes what it is told, so
//! tests can also produce invalid files. Uses BPAF naming (query/target as in the specification).

use super::bytes::crc32;
use crate::uleb::zig_zag_encode;
use std::collections::HashMap;

pub fn uleb(out: &mut Vec<u8>, mut v: u64) {
    while v >= 0x80 {
        out.push((v & 0x7F) as u8 | 0x80);
        v >>= 7;
    }
    out.push(v as u8);
}

pub fn zigzag(out: &mut Vec<u8>, v: i64) {
    uleb(out, zig_zag_encode(v));
}

pub fn string(out: &mut Vec<u8>, s: &str) {
    uleb(out, s.len() as u64);
    out.extend_from_slice(s.as_bytes());
}

pub mod kind {
    pub const NUC: u64 = 0x01;
    pub const PROT: u64 = 0x02;
    pub const CIRCULAR: u64 = 0x04;
    pub const HAS_LENGTH: u64 = 0x08;
    pub const HAS_MD5: u64 = 0x10;
    pub const HAS_LETTERS: u64 = 0x20;
    pub const PARTIAL: u64 = 0x40;
    pub const LENGTH_STATED: u64 = 0x80;
}

#[derive(Clone, Debug, Default)]
pub struct TSeq {
    pub name: String,
    pub kind: u64,
    pub length: u64,
    pub md5: [u8; 16],
    /// Letters entry bytes, placed in the letters area when `kind` has HAS_LETTERS.
    pub letters: Vec<u8>,
    /// Write this (offset, byte_len) instead of the real letters location.
    pub letters_location: Option<(u64, u64)>,
}

impl TSeq {
    pub fn new(name: &str, kind: u64) -> Self {
        Self {
            name: name.to_string(),
            kind,
            ..Default::default()
        }
    }

    pub fn length(mut self, length: u64) -> Self {
        self.kind |= kind::HAS_LENGTH;
        self.length = length;
        self
    }

    pub fn letters(mut self, entry: Vec<u8>) -> Self {
        self.kind |= kind::HAS_LETTERS;
        self.letters = entry;
        self
    }
}

#[derive(Clone, Debug, PartialEq)]
pub enum TScore {
    Int(i64),
    Float(f32),
}

#[derive(Clone, Debug, PartialEq)]
pub enum TTag {
    Int(i64),
    Float(f32),
    Text(String),
}

#[derive(Clone, Debug, Default)]
pub struct TRecord {
    pub qidx: u64,
    pub q_start: u64,
    pub tidx: u64,
    pub t_start: u64,
    /// Lengths default to what the gap list spans.
    pub q_len: Option<u64>,
    pub t_len: Option<u64>,
    pub midx: u64,
    pub orient_c: bool,
    pub extra_flags: u64,
    pub score: Option<TScore>,
    pub evalue: Option<f64>,
    pub divergence: Option<u16>,
    pub bit_score: Option<f32>,
    pub tags: Vec<(u64, TTag)>,
    pub match0: u64,
    pub pairs: Vec<(i64, u64)>,
}

impl TRecord {
    pub fn spans(&self) -> (u64, u64) {
        let mut q = self.match0;
        let mut t = self.match0;
        for &(indel, m) in &self.pairs {
            q += m;
            t += m;
            if indel > 0 {
                t += indel as u64;
            } else {
                q += indel.unsigned_abs();
            }
        }
        (q, t)
    }

    pub fn q_len(&self) -> u64 {
        self.q_len.unwrap_or_else(|| self.spans().0)
    }

    pub fn t_len(&self) -> u64 {
        self.t_len.unwrap_or_else(|| self.spans().1)
    }

    pub fn flags(&self) -> u64 {
        let mut f = self.extra_flags;
        if self.orient_c {
            f |= 0x01;
        }
        match self.score {
            Some(TScore::Int(_)) => f |= 0x02 | 0x20,
            Some(TScore::Float(_)) => f |= 0x02,
            None => {}
        }
        if self.evalue.is_some() {
            f |= 0x04;
        }
        if self.divergence.is_some() {
            f |= 0x08;
        }
        if self.bit_score.is_some() {
            f |= 0x10;
        }
        if !self.tags.is_empty() {
            f |= 0x40;
        }
        f
    }
}

#[derive(Clone, Debug)]
pub struct TBlock {
    pub codec: u8,
    pub delta: u8,
    pub records: Vec<TRecord>,
}

impl TBlock {
    pub fn plain(records: Vec<TRecord>) -> Self {
        Self {
            codec: 0,
            delta: 0,
            records,
        }
    }
}

#[derive(Clone, Debug)]
pub struct TFile {
    pub version: u8,
    pub reserved: u8,
    pub names: Vec<String>,
    pub queries: Vec<TSeq>,
    pub targets: Vec<TSeq>,
    pub sort: u8,
    pub blocks: Vec<TBlock>,
    pub tags: Vec<(String, u8)>,
    /// Raw origin bytes (§8.5).
    pub origin: Vec<u8>,
    pub meta: Vec<(String, String)>,
    pub sections: Vec<(u64, Vec<u8>)>,
    /// Bytes appended to the tail's raw content after the sections.
    pub tail_extra: Vec<u8>,
    pub tail_codec: u8,
}

impl Default for TFile {
    fn default() -> Self {
        Self {
            version: 1,
            reserved: 0,
            names: vec![],
            queries: vec![],
            targets: vec![],
            sort: 0,
            blocks: vec![],
            tags: vec![],
            origin: vec![0],
            meta: vec![],
            sections: vec![],
            tail_extra: vec![],
            tail_codec: 0,
        }
    }
}

fn encode_record(r: &TRecord, delta: u8, prev: &mut (u64, u64, u64, u64)) -> Vec<u8> {
    let mut body = Vec::new();
    let lead = |out: &mut Vec<u8>, bit: u8, value: u64, base: u64| {
        if delta & bit != 0 {
            zigzag(out, value.wrapping_sub(base) as i64);
        } else {
            uleb(out, value);
        }
    };
    let q_base = if r.qidx == prev.0 { prev.1 } else { 0 };
    let t_base = if r.tidx == prev.2 { prev.3 } else { 0 };
    lead(&mut body, 0x01, r.qidx, prev.0);
    lead(&mut body, 0x02, r.q_start, q_base);
    lead(&mut body, 0x04, r.tidx, prev.2);
    lead(&mut body, 0x08, r.t_start, t_base);
    *prev = (r.qidx, r.q_start, r.tidx, r.t_start);

    uleb(&mut body, r.q_len());
    uleb(&mut body, r.t_len());
    uleb(&mut body, r.midx);
    uleb(&mut body, r.flags());
    match r.score {
        Some(TScore::Int(s)) => zigzag(&mut body, s),
        Some(TScore::Float(s)) => body.extend_from_slice(&s.to_le_bytes()),
        None => {}
    }
    if let Some(e) = r.evalue {
        body.extend_from_slice(&e.to_le_bytes());
    }
    if let Some(d) = r.divergence {
        body.extend_from_slice(&d.to_le_bytes());
    }
    if let Some(b) = r.bit_score {
        body.extend_from_slice(&b.to_le_bytes());
    }
    if !r.tags.is_empty() {
        uleb(&mut body, r.tags.len() as u64);
        for (n, v) in &r.tags {
            uleb(&mut body, *n);
            match v {
                TTag::Int(i) => zigzag(&mut body, *i),
                TTag::Float(f) => body.extend_from_slice(&f.to_le_bytes()),
                TTag::Text(s) => string(&mut body, s),
            }
        }
    }
    uleb(&mut body, r.pairs.len() as u64);
    uleb(&mut body, r.match0);
    for &(indel, m) in &r.pairs {
        zigzag(&mut body, indel);
        uleb(&mut body, m);
    }

    let mut out = Vec::new();
    uleb(&mut out, body.len() as u64);
    out.extend_from_slice(&body);
    out
}

fn write_stored(out: &mut Vec<u8>, header: &[u8], codec: u8, raw: &[u8]) {
    let stored = if codec == 1 {
        zstd::bulk::compress(raw, 3).unwrap()
    } else {
        raw.to_vec()
    };
    let start = out.len();
    out.extend_from_slice(header);
    uleb(out, raw.len() as u64);
    uleb(out, stored.len() as u64);
    out.extend_from_slice(&stored);
    let crc = crc32(&out[start..]);
    out.extend_from_slice(&crc.to_le_bytes());
}

fn write_table(out: &mut Vec<u8>, seqs: &[TSeq], locations: &[Option<(u64, u64)>]) {
    uleb(out, seqs.len() as u64);
    for (s, loc) in seqs.iter().zip(locations) {
        string(out, &s.name);
        uleb(out, s.kind);
        if s.kind & kind::HAS_LENGTH != 0 {
            uleb(out, s.length);
        }
        if s.kind & kind::HAS_MD5 != 0 {
            out.extend_from_slice(&s.md5);
        }
        if s.kind & kind::HAS_LETTERS != 0 {
            let (offset, len) = s.letters_location.or(*loc).unwrap_or((0, 0));
            uleb(out, offset);
            uleb(out, len);
        }
    }
}

impl TFile {
    pub fn build(&self) -> Vec<u8> {
        let mut out = b"BPAF\x01".to_vec();
        out.push(self.version);
        out.push(self.reserved);

        // Blocks, and the index entries describing them.
        let mut index = Vec::new();
        let mut reach: HashMap<u64, u64> = HashMap::new();
        for block in &self.blocks {
            let offset = out.len() as u64;
            let mut raw = Vec::new();
            let mut prev = (0, 0, 0, 0);
            for r in &block.records {
                raw.extend(encode_record(r, block.delta, &mut prev));
            }
            let mut header = vec![block.codec, block.delta];
            uleb(&mut header, block.records.len() as u64);
            write_stored(&mut out, &header, block.codec, &raw);

            let side = |r: &TRecord| match self.sort {
                2 => (r.tidx, r.t_start, r.t_start + r.t_len() - 1),
                _ => (r.qidx, r.q_start, r.q_start + r.q_len() - 1),
            };
            for r in &block.records {
                let (idx, _, end) = side(r);
                let e = reach.entry(idx).or_insert(0);
                *e = (*e).max(end);
            }
            let first = side(&block.records[0]);
            let last = side(block.records.last().unwrap());
            index.push((
                offset,
                block.records.len() as u64,
                [first.0, first.1, last.0, reach[&last.0]],
            ));
        }

        // Letters.
        let place = |seqs: &[TSeq], out: &mut Vec<u8>| -> Vec<Option<(u64, u64)>> {
            seqs.iter()
                .map(|s| {
                    (s.kind & kind::HAS_LETTERS != 0 && s.letters_location.is_none()).then(|| {
                        let offset = out.len() as u64;
                        out.extend_from_slice(&s.letters);
                        (offset, s.letters.len() as u64)
                    })
                })
                .collect()
        };
        let q_locs = place(&self.queries, &mut out);
        let t_locs = place(&self.targets, &mut out);

        // Tail.
        let mut raw = Vec::new();
        uleb(&mut raw, self.names.len() as u64);
        for n in &self.names {
            string(&mut raw, n);
        }
        write_table(&mut raw, &self.queries, &q_locs);
        write_table(&mut raw, &self.targets, &t_locs);
        raw.push(self.sort);
        uleb(&mut raw, index.len() as u64);
        for (offset, n, info) in &index {
            uleb(&mut raw, *offset);
            uleb(&mut raw, *n);
            if self.sort != 0 {
                for v in info {
                    uleb(&mut raw, *v);
                }
            }
        }
        uleb(&mut raw, self.tags.len() as u64);
        for (name, t) in &self.tags {
            string(&mut raw, name);
            raw.push(*t);
        }
        raw.extend_from_slice(&self.origin);
        uleb(&mut raw, self.meta.len() as u64);
        for (k, v) in &self.meta {
            string(&mut raw, k);
            string(&mut raw, v);
        }
        uleb(&mut raw, self.sections.len() as u64);
        for (id, data) in &self.sections {
            uleb(&mut raw, *id);
            uleb(&mut raw, data.len() as u64);
            raw.extend_from_slice(data);
        }
        raw.extend_from_slice(&self.tail_extra);

        let tail_start = out.len() as u64;
        write_stored(&mut out, &[self.tail_codec], self.tail_codec, &raw);

        out.extend_from_slice(&tail_start.to_le_bytes());
        out.extend_from_slice(b"BPAF\x01");
        out
    }
}

/// Encode a nucleotide sequence as a §7.1 entry (no cyclic runs; lower case becomes masks).
pub fn encode_nucleotides(seq: &[u8]) -> Vec<u8> {
    const FOUR_BIT: &[u8; 16] = b"ACGTBDHKMNRSVWXY";

    let mut run_ends: Vec<u32> = vec![];
    let mut run_data_ends: Vec<u32> = vec![];
    let mut two_bit: Vec<u8> = vec![];
    let mut four_bit: Vec<u8> = vec![];

    for (i, &c) in seq.iter().enumerate() {
        let upper = c.to_ascii_uppercase();
        let code = FOUR_BIT.iter().position(|&x| x == upper).unwrap() as u8;
        let want_odd = code >= 4;
        // Open runs until the current run has the right kind.
        while run_ends.is_empty() || ((run_ends.len() - 1) % 2 == 1) != want_odd {
            // Each stream's running total continues from the previous run of the same kind.
            let prev_total = if run_ends.len() >= 2 {
                run_data_ends[run_ends.len() - 2]
            } else {
                0
            };
            run_ends.push(i as u32);
            run_data_ends.push(prev_total);
        }
        *run_ends.last_mut().unwrap() += 1;
        *run_data_ends.last_mut().unwrap() += 1;
        if want_odd {
            four_bit.push(code);
        } else {
            two_bit.push(code);
        }
    }

    let mut masks: Vec<(u32, u32)> = vec![];
    for (i, c) in seq.iter().enumerate() {
        if c.is_ascii_lowercase() {
            match masks.last_mut() {
                Some((s, z)) if *s + *z == i as u32 => *z += 1,
                _ => masks.push((i as u32, 1)),
            }
        }
    }

    let mut out = Vec::new();
    out.extend_from_slice(&(run_ends.len() as u32).to_le_bytes());
    for v in run_ends.iter().chain(&run_data_ends) {
        out.extend_from_slice(&v.to_le_bytes());
    }
    out.extend_from_slice(&(masks.len() as u32).to_le_bytes());
    for (s, _) in &masks {
        out.extend_from_slice(&s.to_le_bytes());
    }
    for (_, z) in &masks {
        out.extend_from_slice(&z.to_le_bytes());
    }
    for chunk in two_bit.chunks(4) {
        let mut b = 0u8;
        for (k, &c) in chunk.iter().enumerate() {
            b |= c << (6 - 2 * k);
        }
        out.push(b);
    }
    for chunk in four_bit.chunks(2) {
        let mut b = 0u8;
        for (k, &c) in chunk.iter().enumerate() {
            b |= c << (4 - 4 * k);
        }
        out.push(b);
    }
    out
}

/// Encode a §7.3 partial entry: `stretches` are (gap, len); `whole` holds their letters.
pub fn encode_partial(stretches: &[(u64, u64)], whole: Vec<u8>) -> Vec<u8> {
    let mut out = Vec::new();
    uleb(&mut out, stretches.len() as u64);
    for &(gap, len) in stretches {
        uleb(&mut out, gap);
        uleb(&mut out, len);
    }
    out.extend(whole);
    out
}
