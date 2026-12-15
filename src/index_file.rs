//! File format of a saved exact-mode index.
//!
//! ```text
//! 8 bytes   magic "NCLZIDX\n"
//! u32 LE    format version
//! u32 LE    length of the header text in bytes
//! text      UTF-8 "key=value" lines describing the index
//! payload   the k-mers: 1024 shards as a bincode `Vec<Vec<u64>>` (fixed-width integers)
//! ```
//!
//! Indexes saved before the header existed are the payload alone, with one extra value
//! among the k-mers (`Alphabet::sentinel`) marking k and the alphabet. They can still be
//! read; see `read_header`, which returns `None` for them.
use crate::kmer_ops::Alphabet;

use bincode::{config, encode_into_std_write};
use std::io::{self, Read, Seek, SeekFrom, Write};

pub const MAGIC: &[u8; 8] = b"NCLZIDX\n";
pub const FORMAT_VERSION: u32 = 1;
/// Number of shards the k-mers are split into; a k-mer's shard is part of the format.
pub const SHARDS: usize = 1024;
const MAX_HEADER_BYTES: usize = 1 << 20;

/// What a saved index contains and how it was made.
#[derive(Clone, Debug, PartialEq)]
pub struct IndexHeader {
    /// Version of nucleaze that wrote the file.
    pub nucleaze_version: String,
    pub alphabet: Alphabet,
    pub k: usize,
    /// Nucleotide k-mers are stored in canonical form. Always false for other alphabets,
    /// where `--canonical` has no effect.
    pub canonical: bool,
    /// Number of k-mers in the payload.
    pub kmers: u64,
    /// File name of the reference the index was built from.
    pub reference: String,
    /// K-mers removed by `--subtract`, over every run that changed this index.
    pub subtracted: u64,
    /// File names of the `--subtract` lists applied.
    pub subtract_files: Vec<String>,
    /// Strictest `--mindistinct` applied (0 = none).
    pub min_distinct: u32,
    /// Strictest `--minentropy` applied (0 = none).
    pub min_entropy: f64,
    /// K-mers removed by `--mindistinct` and `--minentropy`.
    pub low_complexity_removed: u64,
}

impl IndexHeader {
    /// Header of an index with no filters applied yet.
    pub fn new(alphabet: Alphabet, k: usize, canonical: bool, reference: &str) -> Self {
        IndexHeader {
            nucleaze_version: env!("CARGO_PKG_VERSION").to_string(),
            alphabet,
            k,
            canonical: canonical && alphabet == Alphabet::Nt,
            kmers: 0,
            reference: reference.to_string(),
            subtracted: 0,
            subtract_files: Vec::new(),
            min_distinct: 0,
            min_entropy: 0.0,
            low_complexity_removed: 0,
        }
    }

    /// The header as `key=value` lines, the form stored in the file.
    pub fn to_text(&self) -> String {
        let mut text = format!(
            "nucleaze_version={}\nalphabet={}\nk={}\ncanonical={}\nkmers={}\nshards={}\n\
             reference={}\nsubtracted={}\n",
            one_line(&self.nucleaze_version),
            self.alphabet.name(),
            self.k,
            self.canonical,
            self.kmers,
            SHARDS,
            one_line(&self.reference),
            self.subtracted,
        );
        for file in &self.subtract_files {
            text.push_str(&format!("subtract_file={}\n", one_line(file)));
        }
        text.push_str(&format!(
            "min_distinct={}\nmin_entropy={}\nlow_complexity_removed={}\n",
            self.min_distinct, self.min_entropy, self.low_complexity_removed
        ));
        text
    }

    /// Parse `to_text` output. Keys this version does not know are ignored, so later
    /// versions can add keys without a new format version.
    pub fn from_text(text: &str) -> Result<Self, String> {
        let mut header = IndexHeader::new(Alphabet::Nt, 0, false, "");
        header.nucleaze_version = String::new();
        let (mut alphabet, mut k, mut canonical, mut kmers) = (None, None, None, None);
        for line in text.lines().filter(|line| !line.is_empty()) {
            let (key, value) = line
                .split_once('=')
                .ok_or_else(|| format!("header line without '=': {}", one_line(line)))?;
            let bad = || format!("header has an invalid value: {}", one_line(line));
            match key {
                "nucleaze_version" => header.nucleaze_version = one_line(value),
                "alphabet" => alphabet = Some(Alphabet::parse(value).ok_or_else(bad)?),
                "k" => k = Some(value.parse::<usize>().map_err(|_| bad())?),
                "canonical" => canonical = Some(value.parse::<bool>().map_err(|_| bad())?),
                "kmers" => kmers = Some(value.parse::<u64>().map_err(|_| bad())?),
                "shards" => {
                    if value.parse::<usize>().map_err(|_| bad())? != SHARDS {
                        return Err(format!(
                            "index has {} shards, this version reads {SHARDS}",
                            one_line(value)
                        ));
                    }
                }
                "reference" => header.reference = one_line(value),
                "subtracted" => header.subtracted = value.parse().map_err(|_| bad())?,
                "subtract_file" => header.subtract_files.push(one_line(value)),
                "min_distinct" => header.min_distinct = value.parse().map_err(|_| bad())?,
                "min_entropy" => {
                    let entropy = value.parse::<f64>().map_err(|_| bad())?;
                    if entropy.is_nan() {
                        return Err(bad());
                    }
                    header.min_entropy = entropy;
                }
                "low_complexity_removed" => {
                    header.low_complexity_removed = value.parse().map_err(|_| bad())?
                }
                _ => {}
            }
        }
        let missing = |key: &str| format!("header does not give {key}");
        header.alphabet = alphabet.ok_or_else(|| missing("alphabet"))?;
        header.k = k.ok_or_else(|| missing("k"))?;
        header.canonical = canonical.ok_or_else(|| missing("canonical"))?;
        header.kmers = kmers.ok_or_else(|| missing("kmers"))?;
        let max_k = match header.alphabet {
            Alphabet::Nt => 32,
            other => other.max_k(),
        };
        if header.k == 0 || header.k > max_k {
            return Err(format!(
                "header gives k={}, outside 1 to {} for {}",
                header.k,
                max_k,
                header.alphabet.name()
            ));
        }
        Ok(header)
    }

    /// One line for the log, such as
    /// `murphy10 k=13, built from refs.fa; 49973 k-mer(s) subtracted (human.bin); min entropy 2`.
    pub fn describe(&self) -> String {
        let mut parts = vec![format!(
            "{} k={}{}",
            self.alphabet.name(),
            self.k,
            if self.canonical { " canonical" } else { "" }
        )];
        if !self.reference.is_empty() {
            parts[0].push_str(&format!(", built from {}", self.reference));
        }
        if self.subtracted > 0 || !self.subtract_files.is_empty() {
            parts.push(format!(
                "{} k-mer(s) subtracted ({})",
                self.subtracted,
                self.subtract_files.join(", ")
            ));
        }
        if self.min_distinct > 0 {
            parts.push(format!("min distinct letters {}", self.min_distinct));
        }
        if self.min_entropy > 0.0 {
            parts.push(format!("min entropy {}", self.min_entropy));
        }
        parts.join("; ")
    }
}

/// Header values are single lines.
fn one_line(value: &str) -> String {
    value
        .chars()
        .map(|c| if c.is_control() { '_' } else { c })
        .collect()
}

/// Read the header at the start of a saved index, leaving `reader` at the payload.
/// Returns `None`, with nothing consumed, for an index saved before headers existed.
pub fn read_header<R: Read + Seek>(reader: &mut R) -> Result<Option<IndexHeader>, String> {
    let io_err = |e: io::Error| format!("cannot read it: {e}");
    // A legacy index starts with its shard count (1024 as a u64), never with the magic.
    let start = reader.stream_position().map_err(io_err)?;
    let mut magic = [0; MAGIC.len()];
    match reader.read_exact(&mut magic) {
        Ok(()) if &magic == MAGIC => {}
        Ok(()) => {
            reader.seek(SeekFrom::Start(start)).map_err(io_err)?;
            return Ok(None);
        }
        Err(e) if e.kind() == io::ErrorKind::UnexpectedEof => {
            reader.seek(SeekFrom::Start(start)).map_err(io_err)?;
            return Ok(None);
        }
        Err(e) => return Err(io_err(e)),
    }

    let mut word = [0u8; 4];
    reader.read_exact(&mut word).map_err(io_err)?;
    let version = u32::from_le_bytes(word);
    if version != FORMAT_VERSION {
        return Err(format!(
            "it uses index format {version}; this nucleaze reads format {FORMAT_VERSION}"
        ));
    }
    reader.read_exact(&mut word).map_err(io_err)?;
    let length = u32::from_le_bytes(word) as usize;
    if length > MAX_HEADER_BYTES {
        return Err("its header is implausibly long".to_string());
    }
    let mut text = vec![0u8; length];
    reader.read_exact(&mut text).map_err(io_err)?;
    let text = String::from_utf8(text).map_err(|_| "its header is not text".to_string())?;
    IndexHeader::from_text(&text).map(Some)
}

/// Read the k-mer shards that follow the header (or make up a whole legacy index).
pub fn read_kmers<R: Read + Seek>(
    reader: &mut R,
    expected_kmers: Option<u64>,
) -> Result<Vec<Vec<u64>>, String> {
    let io_err = |e: io::Error| format!("its k-mers cannot be read: {e}");
    let shard_count = read_u64(reader).map_err(io_err)?;
    if shard_count != SHARDS as u64 {
        return Err(format!("it has {shard_count} shards instead of {SHARDS}"));
    }

    let start = reader.stream_position().map_err(io_err)?;
    let end = reader.seek(SeekFrom::End(0)).map_err(io_err)?;
    reader.seek(SeekFrom::Start(start)).map_err(io_err)?;
    let bytes = end.saturating_sub(start);
    if bytes < shard_count * 8 || bytes % 8 != 0 {
        return Err("its k-mers cannot be read: incomplete payload".to_string());
    }
    let payload_kmers = bytes / 8 - shard_count;
    if let Some(expected) = expected_kmers
        && payload_kmers != expected
    {
        return Err(format!(
            "its header says {expected} k-mers but its payload has space for {payload_kmers}"
        ));
    }

    // The bincode format is fixed-width little-endian. Validate each vector length
    // against its share of the file before allocating, including for legacy indexes.
    let mut remaining = payload_kmers;
    let mut shards = Vec::with_capacity(SHARDS);
    let mut block = [0u8; 8192];
    for _ in 0..SHARDS {
        let count = read_u64(reader).map_err(io_err)?;
        if count > remaining {
            return Err("its k-mers cannot be read: shard length exceeds payload".to_string());
        }
        let length = usize::try_from(count).map_err(|_| "its shard is too large".to_string())?;
        let mut shard = Vec::new();
        shard
            .try_reserve_exact(length)
            .map_err(|e| format!("cannot allocate space for its k-mers: {e}"))?;
        while shard.len() < length {
            let size = (length - shard.len()).min(block.len() / 8) * 8;
            reader.read_exact(&mut block[..size]).map_err(io_err)?;
            shard.extend(
                block[..size]
                    .chunks_exact(8)
                    .map(|word| u64::from_le_bytes(word.try_into().unwrap())),
            );
        }
        remaining -= count;
        shards.push(shard);
    }
    if remaining != 0 {
        return Err("its k-mers cannot be read: trailing payload data".to_string());
    }
    Ok(shards)
}

fn read_u64(reader: &mut impl Read) -> io::Result<u64> {
    let mut word = [0u8; 8];
    reader.read_exact(&mut word)?;
    Ok(u64::from_le_bytes(word))
}

/// Write a complete index file. `header.kmers` must equal the number of k-mers in `shards`.
pub fn write_index<W: Write>(
    writer: &mut W,
    header: &IndexHeader,
    shards: &Vec<Vec<u64>>,
) -> Result<(), Box<dyn std::error::Error>> {
    let text = header.to_text();
    if text.len() > MAX_HEADER_BYTES {
        return Err(io::Error::new(io::ErrorKind::InvalidInput, "index header is too long").into());
    }
    writer.write_all(MAGIC)?;
    writer.write_all(&FORMAT_VERSION.to_le_bytes())?;
    writer.write_all(&(text.len() as u32).to_le_bytes())?;
    writer.write_all(text.as_bytes())?;
    encode_into_std_write(shards, writer, config::standard().with_fixed_int_encoding())?;
    writer.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    fn example() -> IndexHeader {
        let mut header = IndexHeader::new(Alphabet::Murphy10, 13, true, "refs.fa");
        header.kmers = 3;
        header.subtracted = 7;
        header.subtract_files = vec!["human shared.bin".to_string(), "cow.bin".to_string()];
        header.min_distinct = 6;
        header.min_entropy = 2.25;
        header.low_complexity_removed = 11;
        header
    }

    fn shards_with(kmers: &[u64]) -> Vec<Vec<u64>> {
        let mut shards = vec![Vec::new(); SHARDS];
        shards[5] = kmers.to_vec();
        shards
    }

    #[test]
    fn header_and_kmers_survive_a_round_trip() {
        let header = example();
        let shards = shards_with(&[1, 2, 3]);
        let mut bytes = Vec::new();
        write_index(&mut bytes, &header, &shards).unwrap();

        let mut reader = io::BufReader::with_capacity(3, Cursor::new(bytes));
        assert_eq!(read_header(&mut reader).unwrap(), Some(header));
        assert_eq!(read_kmers(&mut reader, Some(3)).unwrap(), shards);
    }

    #[test]
    fn canonical_is_recorded_only_for_nucleotide_indexes() {
        assert!(IndexHeader::new(Alphabet::Nt, 24, true, "").canonical);
        assert!(!IndexHeader::new(Alphabet::Wobble, 12, true, "").canonical);
        assert!(!example().canonical);
    }

    #[test]
    fn a_legacy_index_has_no_header_and_is_left_unread() {
        let shards = shards_with(&[9]);
        let mut bytes = Vec::new();
        encode_into_std_write(
            &shards,
            &mut bytes,
            config::standard().with_fixed_int_encoding(),
        )
        .unwrap();
        let mut reader = Cursor::new(bytes);
        assert_eq!(read_header(&mut reader).unwrap(), None);
        assert_eq!(read_kmers(&mut reader, None).unwrap(), shards);
    }

    #[test]
    fn unknown_keys_are_ignored_and_required_keys_are_not() {
        let text = format!("{}future_key=anything\n", example().to_text());
        assert_eq!(IndexHeader::from_text(&text).unwrap(), example());

        let without_k = example().to_text().replace("k=13\n", "");
        assert!(
            IndexHeader::from_text(&without_k)
                .unwrap_err()
                .contains("does not give k")
        );
        let big_k = example().to_text().replace("k=13\n", "k=17\n");
        assert!(
            IndexHeader::from_text(&big_k)
                .unwrap_err()
                .contains("outside 1 to 16")
        );
    }

    #[test]
    fn a_newer_format_version_and_a_wrong_shard_count_are_refused() {
        let mut bytes = Vec::new();
        write_index(&mut bytes, &example(), &shards_with(&[1, 2, 3])).unwrap();
        bytes[8] = 2;
        assert!(
            read_header(&mut Cursor::new(bytes))
                .unwrap_err()
                .contains("index format 2")
        );

        let mut short = Vec::new();
        encode_into_std_write(
            &vec![vec![1u64]; 4],
            &mut short,
            config::standard().with_fixed_int_encoding(),
        )
        .unwrap();
        assert!(
            read_kmers(&mut Cursor::new(short), None)
                .unwrap_err()
                .contains("4 shards")
        );
    }

    #[test]
    fn an_oversized_header_is_rejected_before_writing() {
        let mut header = example();
        header.reference = "x".repeat(MAX_HEADER_BYTES);
        let mut bytes = Vec::new();
        assert!(write_index(&mut bytes, &header, &shards_with(&[1, 2, 3])).is_err());
        assert!(bytes.is_empty());
    }

    #[test]
    fn file_names_with_line_breaks_stay_on_one_line() {
        let mut header = example();
        header.reference = "odd\nkmers=99".to_string();
        let parsed = IndexHeader::from_text(&header.to_text()).unwrap();
        assert_eq!(parsed.kmers, 3);
        assert_eq!(parsed.reference, "odd_kmers=99");
    }

    #[test]
    fn nan_entropy_metadata_is_rejected() {
        let text = example()
            .to_text()
            .replace("min_entropy=2.25", "min_entropy=NaN");
        let error = IndexHeader::from_text(&text).unwrap_err();
        assert_eq!(error, "header has an invalid value: min_entropy=NaN");
    }

    #[test]
    fn parsed_header_text_is_safe_to_log() {
        let text = example().to_text().replace("refs.fa", "refs\x1b.fa");
        let header = IndexHeader::from_text(&text).unwrap();
        assert_eq!(header.reference, "refs_.fa");

        let invalid = text.replace("k=13", "k=\x1b");
        let error = IndexHeader::from_text(&invalid).unwrap_err();
        assert_eq!(error, "header has an invalid value: k=_");
    }

    #[test]
    fn describe_lists_the_filters_that_were_applied() {
        assert_eq!(
            example().describe(),
            "murphy10 k=13, built from refs.fa; 7 k-mer(s) subtracted (human shared.bin, cow.bin); \
             min distinct letters 6; min entropy 2.25"
        );
        assert_eq!(
            IndexHeader::new(Alphabet::Nt, 24, true, "").describe(),
            "nt k=24 canonical"
        );
    }
}
