//! Pure-Rust BGZF / BAM v1 binary alignment reader (zero C/FFI dependencies).
//! Preserves full CIGAR, base qualities, indels, strand provenance, and QNAME mate-pair geometry.

use anyhow::{ bail, Context, Result };
use flate2::read::MultiGzDecoder;
use std::collections::BTreeMap;
use std::fs::File;
use std::io::{ BufReader, Read };
use std::path::Path;

use crate::pack::canonical_contig_alias;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct AlignedBaseObs {
    pub r_pos: u32, // 1-based reference position
    pub base: u8,   // 0=A, 1=C, 2=G, 3=T
    pub qual: u8,
    pub has_fwd: bool,
    pub has_rev: bool,
}

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum IndelKind {
    Insertion(Vec<u8>), // Inserted uppercase ACGT bytes immediately after `pos`
    Deletion(u32),      // Deleted length starting at `pos + 1` (anchored at `pos`, or 1-based deleted span `pos+1..=pos+len`)
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct IndelObs {
    pub anchor_pos: u32, // 1-based reference position immediately preceding the indel (VCF/pileup style)
    pub kind: IndelKind,
    pub mean_qual: u8,
    pub has_fwd: bool,
    pub has_rev: bool,
}

#[derive(Debug, Clone, Copy, Default)]
pub struct BamStreamStats {
    pub primary_mapped_total: u64,
    pub primary_mapped_passing_mapq: u64,
}

#[derive(Debug, Clone)]
pub struct BamRead {
    pub qname: String,
    pub contig_idx: usize,
    pub flag: u16,
    pub mapq: u8,
    pub left_pos: u32,  // 1-based leftmost aligned ref base
    pub right_pos: u32, // 1-based rightmost aligned ref base
    pub is_rev: bool,
    pub can_pair_same_contig: bool,
    pub bases: Vec<AlignedBaseObs>, // Filtered to A/C/G/T (all quals retained so callers pick threshold)
    pub indels: Vec<IndelObs>,
}

impl BamRead {
    #[inline]
    pub fn aligned_5prime(&self) -> u32 {
        if self.is_rev {
            self.right_pos
        } else {
            self.left_pos
        }
    }
}

#[inline]
fn decode_bam_nibble(nib: u8) -> u8 {
    match nib {
        1 => 0, // A
        2 => 1, // C
        4 => 2, // G
        8 => 3, // T
        _ => 4, // N / IUPAC
    }
}

fn read_exact_or_eof<R: Read>(r: &mut R, buf: &mut [u8]) -> Result<bool> {
    let mut got = 0usize;
    while got < buf.len() {
        let n = r.read(&mut buf[got..])?;
        if n == 0 {
            if got == 0 {
                return Ok(false);
            }
            bail!("Unexpected EOF inside BAM record");
        }
        got += n;
    }
    Ok(true)
}

/// Sequential BAM v1 auxiliary TLV walk detecting the SAMv1 `CG:B,I` (>65,535 CIGAR ops) sentinel.
fn has_cg_long_cigar_tag(aux: &[u8]) -> bool {
    let mut i = 0usize;
    while i + 3 <= aux.len() {
        let t0 = aux[i];
        let t1 = aux[i + 1];
        let vtype = aux[i + 2];
        i += 3;
        match vtype {
            b'A' | b'c' | b'C' => {
                if i + 1 > aux.len() {
                    break;
                }
                i += 1;
            }
            b's' | b'S' => {
                if i + 2 > aux.len() {
                    break;
                }
                i += 2;
            }
            b'i' | b'I' | b'f' => {
                if i + 4 > aux.len() {
                    break;
                }
                i += 4;
            }
            b'd' => {
                if i + 8 > aux.len() {
                    break;
                }
                i += 8;
            }
            b'Z' | b'H' => {
                let Some(rel_nul) = aux[i..].iter().position(|&b| b == 0) else {
                    break;
                };
                i += rel_nul + 1;
            }
            b'B' => {
                if i + 5 > aux.len() {
                    break;
                }
                let sub = aux[i];
                let cnt =
                    u32::from_le_bytes([aux[i + 1], aux[i + 2], aux[i + 3], aux[i + 4]]) as usize;
                i += 5;
                if t0 == b'C' && t1 == b'G' && (sub == b'I' || sub == b'i') {
                    return true;
                }
                let elem_sz = match sub {
                    b'c' | b'C' => 1usize,
                    b's' | b'S' => 2usize,
                    b'i' | b'I' | b'f' => 4usize,
                    b'd' => 8usize,
                    _ => break,
                };
                let Some(byte_len) = cnt.checked_mul(elem_sz) else {
                    break;
                };
                let Some(next_i) = i.checked_add(byte_len) else {
                    break;
                };
                if next_i > aux.len() {
                    break;
                }
                i = next_i;
            }
            _ => break,
        }
    }
    false
}

/// Stream all primary mapped reads (`(flag & 0xF04) == 0`, excluding unmapped, secondary,
/// QC-fail, PCR duplicate, and supplementary split alignments) with `mapq >= min_mapq` from `bam_path`.
/// Maps BAM header reference names onto `contig_names_ordered` (`0..N`) and returns pre/post-MAPQ counts.
pub fn stream_bam_primary_reads<F>(
    bam_path: &Path,
    contig_names_ordered: &[String],
    known_contigs: &BTreeMap<String, Vec<u8>>,
    min_mapq: u8,
    mut callback: F,
) -> Result<BamStreamStats>
where
    F: FnMut(BamRead) -> Result<()>,
{
    let file = File::open(bam_path)
        .with_context(|| format!("opening BAM {}", bam_path.display()))?;
    let mut gz = MultiGzDecoder::new(BufReader::with_capacity(262_144, file));

    let mut magic = [0u8; 4];
    if !read_exact_or_eof(&mut gz, &mut magic)? || &magic != b"BAM\x01" {
        bail!("Invalid BAM magic in {}", bam_path.display());
    }

    let mut i32_buf = [0u8; 4];
    if !read_exact_or_eof(&mut gz, &mut i32_buf)? {
        bail!("Truncated BAM l_text");
    }
    let l_text = i32::from_le_bytes(i32_buf);
    if l_text < 0 {
        bail!("Negative BAM l_text");
    }
    if l_text > 0 {
        let copied = std::io::copy(&mut (&mut gz).take(l_text as u64), &mut std::io::sink())?;
        if copied != l_text as u64 {
            bail!(
                "Truncated BAM header text in {} (expected {} bytes, got {})",
                bam_path.display(),
                l_text,
                copied
            );
        }
    }

    if !read_exact_or_eof(&mut gz, &mut i32_buf)? {
        bail!("Truncated BAM n_ref");
    }
    let n_ref = i32::from_le_bytes(i32_buf);
    if !(0..=4096).contains(&n_ref) {
        bail!("Invalid BAM n_ref={}", n_ref);
    }

    let name_to_cidx: BTreeMap<&str, usize> = contig_names_ordered
        .iter()
        .enumerate()
        .map(|(i, s)| (s.as_str(), i))
        .collect();

    let mut tid_to_cidx: Vec<Option<(usize, u32)>> = Vec::with_capacity(n_ref as usize);
    for _ in 0..n_ref {
        if !read_exact_or_eof(&mut gz, &mut i32_buf)? {
            bail!("Truncated BAM ref l_name");
        }
        let l_name = i32::from_le_bytes(i32_buf);
        if !(1..=1024).contains(&l_name) {
            bail!("Invalid BAM ref l_name={}", l_name);
        }
        let mut rname_bytes = vec![0u8; l_name as usize];
        if !read_exact_or_eof(&mut gz, &mut rname_bytes)? {
            bail!("Truncated BAM ref name");
        }
        if !read_exact_or_eof(&mut gz, &mut i32_buf)? {
            bail!("Truncated BAM ref l_ref");
        }
        let l_ref = i32::from_le_bytes(i32_buf);

        let raw_name = std::str::from_utf8(&rname_bytes)
            .unwrap_or("")
            .trim_end_matches('\0');
        let canon = canonical_contig_alias(raw_name, known_contigs);
        if let Some(&cidx) = name_to_cidx.get(canon.as_str()) {
            let clen = known_contigs
                .get(&canon)
                .map(|v| v.len() as u32)
                .unwrap_or(l_ref.max(0) as u32);
            tid_to_cidx.push(Some((cidx, clen)));
        } else {
            tid_to_cidx.push(None);
        }
    }

    let mut rec_buf: Vec<u8> = Vec::with_capacity(65_536);
    let mut stats = BamStreamStats::default();

    while read_exact_or_eof(&mut gz, &mut i32_buf)? {
        let block_size = i32::from_le_bytes(i32_buf);
        if block_size < 32 {
            bail!("Corrupt BAM block_size={}", block_size);
        }
        let bsz = block_size as usize;
        if rec_buf.len() < bsz {
            rec_buf.resize(bsz, 0);
        }
        if !read_exact_or_eof(&mut gz, &mut rec_buf[..bsz])? {
            bail!("Truncated BAM alignment payload");
        }

        let flag = u16::from_le_bytes([rec_buf[14], rec_buf[15]]);
        if (flag & 0x0F04) != 0 {
            continue;
        }
        let ref_id = i32::from_le_bytes([rec_buf[0], rec_buf[1], rec_buf[2], rec_buf[3]]);
        if ref_id < 0 || (ref_id as usize) >= tid_to_cidx.len() {
            continue;
        }
        let Some((contig_idx, contig_len)) = tid_to_cidx[ref_id as usize] else {
            continue;
        };

        let pos0 = i32::from_le_bytes([rec_buf[4], rec_buf[5], rec_buf[6], rec_buf[7]]);
        if pos0 < 0 {
            continue;
        }
        let pos1 = (pos0 as u32) + 1;
        if pos1 > contig_len {
            continue;
        }

        let l_read_name = rec_buf[8] as usize;
        let mapq = rec_buf[9];
        let n_cigar_op = u16::from_le_bytes([rec_buf[12], rec_buf[13]]) as usize;
        let l_seq = i32::from_le_bytes([rec_buf[16], rec_buf[17], rec_buf[18], rec_buf[19]]);
        let next_ref_id = i32::from_le_bytes([rec_buf[20], rec_buf[21], rec_buf[22], rec_buf[23]]);

        if l_read_name == 0 || l_seq <= 0 {
            continue;
        }
        let l_seq_u = l_seq as usize;
        let cigar_off = 32 + l_read_name;
        let seq_off = cigar_off + 4 * n_cigar_op;
        let qual_off = seq_off + l_seq_u.div_ceil(2);
        let aux_off = qual_off + l_seq_u;
        if aux_off > bsz {
            continue;
        }

        if has_cg_long_cigar_tag(&rec_buf[aux_off..bsz]) {
            bail!(
                "BAM record in {} carries unsupported CG:B,I long-CIGAR sentinel (>65535 CIGAR operations)",
                bam_path.display()
            );
        }
        if n_cigar_op == 0 {
            continue;
        }

        stats.primary_mapped_total += 1;
        if mapq < min_mapq {
            continue;
        }
        stats.primary_mapped_passing_mapq += 1;

        let is_rev = (flag & 0x0010) != 0;
        let has_fwd = !is_rev;
        let has_rev = is_rev;

        let qname_slice = &rec_buf[32..32 + l_read_name];
        let qname_end = qname_slice
            .iter()
            .position(|&b| b == 0)
            .unwrap_or(l_read_name);
        let qname = String::from_utf8_lossy(&qname_slice[..qname_end]).into_owned();

        let seq_bytes = &rec_buf[seq_off..qual_off];
        let qual_bytes = &rec_buf[qual_off..aux_off];

        let mut bases = Vec::with_capacity(l_seq_u);
        let mut indels = Vec::new();
        let mut r_cur = pos1;
        let mut q_cur = 0usize;

        for op_idx in 0..n_cigar_op {
            let co = cigar_off + 4 * op_idx;
            let cg = u32::from_le_bytes([
                rec_buf[co],
                rec_buf[co + 1],
                rec_buf[co + 2],
                rec_buf[co + 3],
            ]);
            let op = cg & 0x0f;
            let len = cg >> 4;
            if len == 0 {
                continue;
            }
            match op {
                0 | 7 | 8 => {
                    // M, =, X
                    for k in 0..len {
                        let rp = r_cur + k;
                        let qp = q_cur + (k as usize);
                        if (1..=contig_len).contains(&rp) && qp < l_seq_u {
                            let nib = (seq_bytes[qp >> 1] >> (((!qp) & 1) << 2)) & 0x0f;
                            let b = decode_bam_nibble(nib);
                            let qv = qual_bytes[qp];
                            if b < 4 && qv != 0xff {
                                bases.push(AlignedBaseObs {
                                    r_pos: rp,
                                    base: b,
                                    qual: qv,
                                    has_fwd,
                                    has_rev,
                                });
                            }
                        }
                    }
                    r_cur += len;
                    q_cur += len as usize;
                }
                1 => {
                    // I (Insertion relative to reference after r_cur - 1)
                    if r_cur > 1 && q_cur + (len as usize) <= l_seq_u {
                        let mut ins_seq = Vec::with_capacity(len as usize);
                        let mut q_sum = 0u32;
                        let mut all_valid = true;
                        for k in 0..(len as usize) {
                            let qp = q_cur + k;
                            let nib = (seq_bytes[qp >> 1] >> (((!qp) & 1) << 2)) & 0x0f;
                            let b = decode_bam_nibble(nib);
                            let qv = qual_bytes[qp];
                            if b < 4 && qv != 0xff {
                                ins_seq.push(b"ACGT"[b as usize]);
                                q_sum += qv as u32;
                            } else {
                                all_valid = false;
                                break;
                            }
                        }
                        if all_valid && !ins_seq.is_empty() {
                            indels.push(IndelObs {
                                anchor_pos: r_cur - 1,
                                kind: IndelKind::Insertion(ins_seq),
                                mean_qual: (q_sum / len.max(1)) as u8,
                                has_fwd,
                                has_rev,
                            });
                        }
                    }
                    q_cur += len as usize;
                }
                2 => {
                    // D (Deletion of `len` reference bases starting at `r_cur`, anchored at `r_cur - 1`)
                    // Derive deletion quality strictly from alignment flanking base qualities (never synthetic!).
                    if r_cur > 1 && r_cur + len - 1 <= contig_len && l_seq_u > 0 {
                        let q_left = if q_cur > 0 && q_cur <= l_seq_u {
                            qual_bytes[q_cur - 1]
                        } else {
                            qual_bytes[0]
                        };
                        let q_right = if q_cur < l_seq_u { qual_bytes[q_cur] } else { q_left };
                        if q_left != 0xff && q_right != 0xff {
                            let mq = (((q_left as u32) + (q_right as u32)) / 2) as u8;
                            indels.push(IndelObs {
                                anchor_pos: r_cur - 1,
                                kind: IndelKind::Deletion(len),
                                mean_qual: mq,
                                has_fwd,
                                has_rev,
                            });
                        }
                    }
                    r_cur += len;
                }
                3 => {
                    // N (spliced ref skip)
                    r_cur += len;
                }
                4 => {
                    // S (soft clip)
                    q_cur += len as usize;
                }
                _ => {} // H, P
            }
        }

        let right_pos = r_cur.saturating_sub(1).clamp(pos1, contig_len);
        let can_pair_same_contig =
            (flag & 0x0001) != 0 && (flag & 0x0008) == 0 && next_ref_id == ref_id;

        callback(BamRead {
            qname,
            contig_idx,
            flag,
            mapq,
            left_pos: pos1,
            right_pos,
            is_rev,
            can_pair_same_contig,
            bases,
            indels,
        })?;
    }

    Ok(stats)
}

#[cfg(test)]
mod tests {
    use super::*;
    use flate2::write::GzEncoder;
    use flate2::Compression;
    use std::io::Write;
    use std::sync::atomic::{ AtomicUsize, Ordering };

    static TMP_COUNTER: AtomicUsize = AtomicUsize::new(0);

    fn write_temp_gz_bam(raw_bam: &[u8]) -> std::path::PathBuf {
        let id = TMP_COUNTER.fetch_add(1, Ordering::Relaxed);
        let path = std::env::temp_dir().join(format!(
            "bircon_bam_unit_{}_{}.bam",
            std::process::id(),
            id
        ));
        let mut enc = GzEncoder::new(Vec::new(), Compression::default());
        enc.write_all(raw_bam).expect("gzip encode");
        let gz_bytes = enc.finish().expect("gzip finish");
        std::fs::write(&path, gz_bytes).expect("write temp bam");
        path
    }

    fn encode_seq_4bit(seq: &[u8]) -> Vec<u8> {
        let mut out = vec![0u8; seq.len().div_ceil(2)];
        for (i, &b) in seq.iter().enumerate() {
            let code = match b {
                b'A' => 1u8,
                b'C' => 2u8,
                b'G' => 4u8,
                b'T' => 8u8,
                _ => 15u8,
            };
            if (i & 1) == 0 {
                out[i >> 1] |= code << 4;
            } else {
                out[i >> 1] |= code;
            }
        }
        out
    }

    fn build_bam_header(refs: &[(&str, i32)], header_text: &[u8]) -> Vec<u8> {
        let mut buf = Vec::new();
        buf.extend_from_slice(b"BAM\x01");
        buf.extend_from_slice(&(header_text.len() as i32).to_le_bytes());
        buf.extend_from_slice(header_text);
        buf.extend_from_slice(&(refs.len() as i32).to_le_bytes());
        for &(name, len) in refs {
            let l_name = (name.len() + 1) as i32;
            buf.extend_from_slice(&l_name.to_le_bytes());
            buf.extend_from_slice(name.as_bytes());
            buf.push(0);
            buf.extend_from_slice(&len.to_le_bytes());
        }
        buf
    }

    struct RawRecSpec<'a> {
        ref_id: i32,
        pos0: i32,
        mapq: u8,
        flag: u16,
        qname: &'a str,
        cigar: &'a [(u32, u32)], // (len, op_code)
        seq: &'a [u8],
        quals: &'a [u8],
        aux: &'a [u8],
    }

    impl<'a> RawRecSpec<'a> {
        fn new(qname: &'a str, pos0: i32, cigar: &'a [(u32, u32)], seq: &'a [u8], quals: &'a [u8]) -> Self {
            Self {
                ref_id: 0,
                pos0,
                mapq: 60,
                flag: 0,
                qname,
                cigar,
                seq,
                quals,
                aux: &[],
            }
        }
    }

    fn append_bam_record(buf: &mut Vec<u8>, spec: &RawRecSpec<'_>) {
        let mut rec = Vec::new();
        let l_read_name = (spec.qname.len() + 1) as u8;
        let n_cigar_op = spec.cigar.len() as u16;
        let l_seq = spec.seq.len() as i32;

        rec.extend_from_slice(&spec.ref_id.to_le_bytes());
        rec.extend_from_slice(&spec.pos0.to_le_bytes());
        rec.push(l_read_name);
        rec.push(spec.mapq);
        rec.extend_from_slice(&0u16.to_le_bytes()); // bin
        rec.extend_from_slice(&n_cigar_op.to_le_bytes());
        rec.extend_from_slice(&spec.flag.to_le_bytes());
        rec.extend_from_slice(&l_seq.to_le_bytes());
        rec.extend_from_slice(&(-1i32).to_le_bytes()); // next_ref_id
        rec.extend_from_slice(&(-1i32).to_le_bytes()); // next_pos
        rec.extend_from_slice(&0i32.to_le_bytes()); // tlen

        rec.extend_from_slice(spec.qname.as_bytes());
        rec.push(0);
        for &(len, op) in spec.cigar {
            let word = (len << 4) | (op & 0x0f);
            rec.extend_from_slice(&word.to_le_bytes());
        }
        rec.extend_from_slice(&encode_seq_4bit(spec.seq));
        rec.extend_from_slice(spec.quals);
        rec.extend_from_slice(spec.aux);

        buf.extend_from_slice(&(rec.len() as i32).to_le_bytes());
        buf.extend_from_slice(&rec);
    }

    #[test]
    fn test_bam_truncated_header_err() {
        let contigs = vec!["NC_045512.2".to_string()];
        let known = BTreeMap::from([("NC_045512.2".to_string(), vec![b'A'; 100])]);

        // 1. Truncated inside l_text payload (`copied != l_text as u64`)
        let mut trunc_text = Vec::new();
        trunc_text.extend_from_slice(b"BAM\x01");
        trunc_text.extend_from_slice(&50i32.to_le_bytes());
        trunc_text.extend_from_slice(b"@HD\tVN:1.6\n"); // only 11 of 50 bytes
        let p1 = write_temp_gz_bam(&trunc_text);
        let res1 = stream_bam_primary_reads(&p1, &contigs, &known, 20, |_| Ok(()));
        let _ = std::fs::remove_file(&p1);
        assert!(res1.is_err(), "truncated header text must return Err");

        // 2. Truncated at exact EOF before ref entry (`read_exact_or_eof` returning false on `l_name`)
        let mut trunc_ref1 = Vec::new();
        trunc_ref1.extend_from_slice(b"BAM\x01");
        trunc_ref1.extend_from_slice(&0i32.to_le_bytes()); // l_text = 0
        trunc_ref1.extend_from_slice(&1i32.to_le_bytes()); // n_ref = 1, then immediate EOF
        let p2 = write_temp_gz_bam(&trunc_ref1);
        let res2 = stream_bam_primary_reads(&p2, &contigs, &known, 20, |_| Ok(()));
        let _ = std::fs::remove_file(&p2);
        assert!(res2.is_err(), "truncated ref l_name must return Err");

        // 3. Truncated at exact EOF before ref `l_ref`
        let mut trunc_ref2 = Vec::new();
        trunc_ref2.extend_from_slice(b"BAM\x01");
        trunc_ref2.extend_from_slice(&0i32.to_le_bytes());
        trunc_ref2.extend_from_slice(&1i32.to_le_bytes());
        trunc_ref2.extend_from_slice(&4i32.to_le_bytes()); // l_name = 4
        trunc_ref2.extend_from_slice(b"chr\0"); // missing l_ref
        let p3 = write_temp_gz_bam(&trunc_ref2);
        let res3 = stream_bam_primary_reads(&p3, &contigs, &known, 20, |_| Ok(()));
        let _ = std::fs::remove_file(&p3);
        assert!(res3.is_err(), "truncated ref l_ref must return Err");
    }

    #[test]
    fn test_bam_flags_mapq_and_cigar_extraction() {
        let contigs = vec!["NC_045512.2".to_string()];
        let known = BTreeMap::from([("NC_045512.2".to_string(), vec![b'A'; 100])]);
        let mut raw = build_bam_header(&[("NC_045512.2", 100)], b"@HD\tVN:1.6\n");

        // Excluded non-primary / unmapped / QC-fail / duplicate flags:
        for bad_flag in [0x0004u16, 0x0100, 0x0200, 0x0400, 0x0800] {
            let mut s = RawRecSpec::new("bad_flag", 0, &[(4, 0)], b"ACGT", &[35; 4]);
            s.flag = bad_flag;
            append_bam_record(&mut raw, &s);
        }

        // Empty CIGAR (`n_cigar_op == 0`) skipped cleanly:
        let empty_cg = RawRecSpec::new("no_cigar", 0, &[], b"ACGT", &[35; 4]);
        append_bam_record(&mut raw, &empty_cg);

        // Low-MAPQ primary mapped read (`mapq = 10 < 20`): counted in `primary_mapped_total` only
        let mut low_mq = RawRecSpec::new("low_mapq", 0, &[(4, 0)], b"ACGT", &[35; 4]);
        low_mq.mapq = 10;
        append_bam_record(&mut raw, &low_mq);

        // Forward primary read (`mapq = 60` default, containing `1S`, `0M`, `2M`, `2I`, `1D`, `2M`, plus `RG:Z:CG_ok\0` aux)
        // Ref positions starting at pos0=9 (pos1=10):
        //   1S -> consumes q[0]='A'
        //   0M -> skipped (len == 0)
        //   2M -> r=10('C', q=30), r=11('G', q=32)
        //   2I -> anchored at 11, inserted "TA", mean_qual = (34+36)/2 = 35
        //   1D -> anchored at 11 (deletes r=12), flanking quals q[4]=36 and q[5]=38 -> mean_qual = 37
        //   2M -> r=13('A', q=38), r=14('C', q=40)
        let fwd_aux = b"RGZCG_ok\0NMi\x02\x00\x00\x00";
        let mut fwd = RawRecSpec::new(
            "fwd_read",
            9,
            &[(1, 4), (0, 0), (2, 0), (2, 1), (1, 2), (2, 0)],
            b"ACGTAAC",
            &[25, 30, 32, 34, 36, 38, 40],
        );
        fwd.aux = fwd_aux;
        append_bam_record(&mut raw, &fwd);

        // Reverse primary read (`flag = 0x0010`, `mapq = 60` default):
        let mut rev = RawRecSpec::new("rev_read", 19, &[(3, 0), (1, 2), (1, 0)], b"TGCA", &[30, 30, 34, 38]);
        rev.flag = 0x0010;
        append_bam_record(&mut raw, &rev);

        let path = write_temp_gz_bam(&raw);
        let mut reads = Vec::new();
        let stats = stream_bam_primary_reads(&path, &contigs, &known, 20, |r| {
            reads.push(r);
            Ok(())
        })
        .expect("stream valid BAM");
        let _ = std::fs::remove_file(&path);

        assert_eq!(stats.primary_mapped_total, 3);
        assert_eq!(stats.primary_mapped_passing_mapq, 2);
        assert_eq!(reads.len(), 2);

        let r0 = &reads[0];
        assert_eq!(r0.qname, "fwd_read");
        assert_eq!(r0.mapq, 60);
        assert!(!r0.is_rev);
        assert_eq!(r0.left_pos, 10);
        assert_eq!(r0.right_pos, 14);
        assert_eq!(
            r0.bases,
            vec![
                AlignedBaseObs { r_pos: 10, base: 1, qual: 30, has_fwd: true, has_rev: false },
                AlignedBaseObs { r_pos: 11, base: 2, qual: 32, has_fwd: true, has_rev: false },
                AlignedBaseObs { r_pos: 13, base: 0, qual: 38, has_fwd: true, has_rev: false },
                AlignedBaseObs { r_pos: 14, base: 1, qual: 40, has_fwd: true, has_rev: false },
            ]
        );
        assert_eq!(
            r0.indels,
            vec![
                IndelObs {
                    anchor_pos: 11,
                    kind: IndelKind::Insertion(b"TA".to_vec()),
                    mean_qual: 35,
                    has_fwd: true,
                    has_rev: false,
                },
                IndelObs {
                    anchor_pos: 11,
                    kind: IndelKind::Deletion(1),
                    mean_qual: 37,
                    has_fwd: true,
                    has_rev: false,
                },
            ]
        );

        let r1 = &reads[1];
        assert_eq!(r1.qname, "rev_read");
        assert!(r1.is_rev);
        assert_eq!(r1.left_pos, 20);
        assert_eq!(r1.right_pos, 24);
        assert!(r1.bases.iter().all(|b| !b.has_fwd && b.has_rev));
        assert_eq!(
            r1.indels,
            vec![IndelObs {
                anchor_pos: 22,
                kind: IndelKind::Deletion(1),
                mean_qual: 36,
                has_fwd: false,
                has_rev: true,
            }]
        );

        // Verify SAMv1 `CG:B,I` long-CIGAR sentinel bails cleanly via sequential TLV walk:
        let mut raw_cg = build_bam_header(&[("NC_045512.2", 100)], b"");
        let mut cg_aux = Vec::new();
        cg_aux.extend_from_slice(b"RGZrun1\0");
        cg_aux.extend_from_slice(b"CGBI");
        cg_aux.extend_from_slice(&1u32.to_le_bytes());
        cg_aux.extend_from_slice(&(4u32 << 4).to_le_bytes());
        let mut cg_rec = RawRecSpec::new("long_cg", 0, &[(4, 4), (4, 3)], b"ACGT", &[35; 4]);
        cg_rec.aux = &cg_aux;
        append_bam_record(&mut raw_cg, &cg_rec);

        let path_cg = write_temp_gz_bam(&raw_cg);
        let err_cg = stream_bam_primary_reads(&path_cg, &contigs, &known, 20, |_| Ok(()));
        let _ = std::fs::remove_file(&path_cg);
        assert!(err_cg.is_err(), "CG:B,I sentinel must bail cleanly");
    }
}
