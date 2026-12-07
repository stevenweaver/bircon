//! Pure-Rust BGZF / BAM v1 binary alignment reader (zero C/FFI dependencies).
//! Preserves full CIGAR, base qualities, indels, and QNAME mate-pair geometry.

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
}

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum IndelKind {
    Insertion(Vec<u8>), // Inserted uppercase ACGT bytes immediately after `pos`
    Deletion(u32),      // Deleted length starting at `pos + 1` (anchored at `pos`, or 1-based deleted span `pos..pos+len-1`)
}

#[derive(Debug, Clone)]
pub struct IndelObs {
    pub anchor_pos: u32, // 1-based reference position immediately preceding the indel (VCF/pileup style)
    pub kind: IndelKind,
    pub mean_qual: u8,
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

/// Stream all primary mapped reads (`(flag & 0xF04) == 0`, excluding unmapped, secondary,
/// QC-fail, PCR duplicate, and supplementary split alignments) from `bam_path`.
/// Maps BAM header reference names onto `contig_names_ordered` (`0..N`).
pub fn stream_bam_primary_reads<F>(
    bam_path: &Path,
    contig_names_ordered: &[String],
    known_contigs: &BTreeMap<String, Vec<u8>>,
    mut callback: F,
) -> Result<()>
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
        std::io::copy(&mut (&mut gz).take(l_text as u64), &mut std::io::sink())?;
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
        read_exact_or_eof(&mut gz, &mut i32_buf)?;
        let l_name = i32::from_le_bytes(i32_buf);
        if !(1..=1024).contains(&l_name) {
            bail!("Invalid BAM ref l_name={}", l_name);
        }
        let mut rname_bytes = vec![0u8; l_name as usize];
        read_exact_or_eof(&mut gz, &mut rname_bytes)?;
        read_exact_or_eof(&mut gz, &mut i32_buf)?;
        let _l_ref = i32::from_le_bytes(i32_buf);

        let raw_name = std::str::from_utf8(&rname_bytes)
            .unwrap_or("")
            .trim_end_matches('\0');
        let canon = canonical_contig_alias(raw_name, known_contigs);
        if let Some(&cidx) = name_to_cidx.get(canon.as_str()) {
            let clen = known_contigs
                .get(&canon)
                .map(|v| v.len() as u32)
                .unwrap_or(_l_ref.max(0) as u32);
            tid_to_cidx.push(Some((cidx, clen)));
        } else {
            tid_to_cidx.push(None);
        }
    }

    let mut rec_buf: Vec<u8> = Vec::with_capacity(65_536);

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
        let qual_off = seq_off + ((l_seq_u + 1) >> 1);
        if qual_off + l_seq_u > bsz {
            continue;
        }

        let qname_slice = &rec_buf[32..32 + l_read_name];
        let qname_end = qname_slice
            .iter()
            .position(|&b| b == 0)
            .unwrap_or(l_read_name);
        let qname = String::from_utf8_lossy(&qname_slice[..qname_end]).into_owned();

        let seq_bytes = &rec_buf[seq_off..qual_off];
        let qual_bytes = &rec_buf[qual_off..qual_off + l_seq_u];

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
            let len = (cg >> 4) as u32;
            match op {
                0 | 7 | 8 => {
                    // M, =, X
                    for k in 0..len {
                        let rp = r_cur + k;
                        let qp = q_cur + (k as usize);
                        if rp >= 1 && rp <= contig_len && qp < l_seq_u {
                            let nib = (seq_bytes[qp >> 1] >> (((!qp) & 1) << 2)) & 0x0f;
                            let b = decode_bam_nibble(nib);
                            let qv = qual_bytes[qp];
                            if b < 4 && qv != 0xff {
                                bases.push(AlignedBaseObs {
                                    r_pos: rp,
                                    base: b,
                                    qual: qv,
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

        let right_pos = r_cur.saturating_sub(1).max(pos1).min(contig_len);
        let is_rev = (flag & 0x0010) != 0;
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

    Ok(())
}
