// Verify every entry of an impg 0.4.1 (f773342) index against the PAFs it was built from.
// The index stores, per alignment, a file index and the BGZF virtual offset + length of its cg:Z payload; impg reads the CIGAR
// back from there at query time. We decode the index with the same serde structs and bincode config as impg, then read each
// PAF ourselves (BGZF blocks parsed here, not with noodles) and compute the uncompressed position of every cg:Z payload.
// An entry is OK when its offset maps to the start of a cg:Z payload of the same length, in the file it names, on a record
// with the same sequence names and coordinates (swapped for the reversed entry). Every record must also own its entries
// (one forward, one reversed unless query == target).
// Usage: impg_index_verify INDEX ALIGNMENT_LIST OUT_PREFIX THREADS
// Writes OUT_PREFIX.per_file.tsv (counts per PAF) and OUT_PREFIX.bad.tsv (every failing entry), logs to stderr.
use serde::Deserialize;
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;
use std::time::Instant;

#[derive(Deserialize)]
#[allow(dead_code)]
struct SequenceIndex { name_to_id: HashMap<String, u32>, id_to_name: HashMap<u32, String>, id_to_len: HashMap<u32, usize>, next_id: u32 }
#[derive(Deserialize)]
struct ForestMap { entries: HashMap<u32, u64> }
#[derive(Deserialize, Clone)]
struct QueryMetadata { query_id: u32, target_start: i32, target_end: i32, query_start: i32, query_end: i32, alignment_file_index: u32, strand_and_data_offset: u64, data_bytes: usize }
#[derive(Deserialize)]
#[allow(dead_code)]
struct SerializableInterval { first: i32, last: i32, metadata: QueryMetadata }

const STRAND_BIT: u64 = 1 << 63;
const REVERSED_BIT: u64 = 1 << 62;

struct Entry { tree: u32, m: QueryMetadata }
struct Rec { len: usize, qname: String, qs: i64, qe: i64, tname: String, ts: i64, te: i64, valid: bool, qspan: i64, tspan: i64, fwd: u32, rev: u32 }

fn log(t0: &Instant, msg: String) { eprintln!("[{:>9.1} s] {}", t0.elapsed().as_secs_f64(), msg); }

fn cigar_spans(c: &[u8]) -> (bool, i64, i64) {
    let (mut q, mut t, mut n, mut ok) = (0i64, 0i64, 0i64, !c.is_empty());
    for &b in c {
        if b.is_ascii_digit() { n = n * 10 + (b - b'0') as i64; continue; }
        match b { b'=' | b'X' | b'M' => { q += n; t += n } b'I' => q += n, b'D' => t += n, _ => { ok = false; break } }
        n = 0;
    }
    (ok, q, t)
}

// Read a BGZF file: returns the uncompressed text and a map compressed block offset -> (uncompressed start, uncompressed size).
fn read_bgzf(path: &str) -> Result<(Vec<u8>, HashMap<u64, (u64, u64)>), String> {
    let mut f = BufReader::with_capacity(1 << 20, File::open(path).map_err(|e| format!("{path}: {e}"))?);
    let (mut text, mut blocks, mut coff) = (Vec::new(), HashMap::new(), 0u64);
    loop {
        let mut h = [0u8; 12];
        match f.read_exact(&mut h) { Ok(()) => {}, Err(e) if e.kind() == std::io::ErrorKind::UnexpectedEof => break, Err(e) => return Err(format!("{path}: {e}")) }
        if h[0] != 31 || h[1] != 139 || h[3] & 4 == 0 { return Err(format!("{path}: not BGZF at compressed offset {coff}")); }
        let xlen = u16::from_le_bytes([h[10], h[11]]) as usize;
        let mut extra = vec![0u8; xlen]; f.read_exact(&mut extra).map_err(|e| format!("{path}: {e}"))?;
        let (mut i, mut bsize) = (0usize, None);
        while i + 4 <= xlen {
            let slen = u16::from_le_bytes([extra[i + 2], extra[i + 3]]) as usize;
            if extra[i] == 66 && extra[i + 1] == 67 && slen == 2 { bsize = Some(u16::from_le_bytes([extra[i + 4], extra[i + 5]]) as usize + 1); }
            i += 4 + slen;
        }
        let bsize = bsize.ok_or(format!("{path}: no BC subfield at {coff}"))?;
        let mut cdata = vec![0u8; bsize - 12 - xlen - 8]; f.read_exact(&mut cdata).map_err(|e| format!("{path}: {e}"))?;
        let mut tail = [0u8; 8]; f.read_exact(&mut tail).map_err(|e| format!("{path}: {e}"))?;
        let isize = u32::from_le_bytes([tail[4], tail[5], tail[6], tail[7]]) as u64;
        let start = text.len() as u64;
        flate2::read::DeflateDecoder::new(&cdata[..]).read_to_end(&mut text).map_err(|e| format!("{path}: inflate at {coff}: {e}"))?;
        if text.len() as u64 - start != isize { return Err(format!("{path}: block at {coff} inflated to {} bytes, ISIZE {isize}", text.len() as u64 - start)); }
        blocks.insert(coff, (start, isize));
        coff += bsize as u64;
    }
    Ok((text, blocks))
}

fn main() {
    let t0 = Instant::now();
    let a: Vec<String> = std::env::args().collect();
    if a.len() != 5 { eprintln!("usage: impg_index_verify INDEX ALIGNMENT_LIST OUT_PREFIX THREADS"); std::process::exit(2); }
    let (index, list, out, threads) = (&a[1], &a[2], &a[3], a[4].parse::<usize>().expect("THREADS"));
    let files: Vec<String> = BufReader::new(File::open(list).expect("list")).lines().map(|l| l.expect("list line").trim().to_string()).filter(|l| !l.is_empty() && !l.starts_with('#')).collect();
    log(&t0, format!("index {index}, list {list} ({} files), out {out}, threads {threads}", files.len()));

    // Decode the index exactly as impg load_from_file / load_tree_from_disk do.
    let cfg = bincode::config::standard();
    let mut r = BufReader::with_capacity(1 << 24, File::open(index).expect("index"));
    let mut hdr = [0u8; 16]; r.read_exact(&mut hdr).expect("header");
    if &hdr[..8] != b"IMPGIDX2" { panic!("magic {:?}, expected IMPGIDX2", String::from_utf8_lossy(&hdr[..8])); }
    let fm_off = u64::from_le_bytes(hdr[8..16].try_into().unwrap());
    let seq: SequenceIndex = bincode::serde::decode_from_std_read(&mut r, cfg).expect("sequence index");
    r.seek(SeekFrom::Start(fm_off)).unwrap();
    let fm: ForestMap = bincode::serde::decode_from_std_read(&mut r, cfg).expect("forest map");
    log(&t0, format!("sequences {}, trees {}", seq.id_to_name.len(), fm.entries.len()));
    let mut trees: Vec<(u32, u64)> = fm.entries.into_iter().collect(); trees.sort_by_key(|x| x.1);
    let mut by_file: Vec<Vec<Entry>> = (0..files.len()).map(|_| Vec::new()).collect();
    let (mut n_entries, mut bad_file_index) = (0u64, 0u64);
    for (tid, off) in &trees {
        r.seek(SeekFrom::Start(*off)).unwrap();
        let (t, ivs): (u32, Vec<SerializableInterval>) = bincode::serde::decode_from_std_read(&mut r, cfg).expect("tree");
        if t != *tid { panic!("tree at {off}: id {t}, forest map says {tid}"); }
        for iv in ivs {
            n_entries += 1;
            let fi = iv.metadata.alignment_file_index as usize;
            if fi >= files.len() { bad_file_index += 1; continue; }
            by_file[fi].push(Entry { tree: t, m: iv.metadata });
        }
    }
    log(&t0, format!("entries {n_entries}, with a file index beyond the list {bad_file_index}"));

    let name = |id: u32| seq.id_to_name.get(&id).map(|s| s.as_str()).unwrap_or("?");
    let next = AtomicUsize::new(0);
    let per_file = Mutex::new(Vec::new());
    let bad = Mutex::new(BufWriter::new(File::create(format!("{out}.bad.tsv")).expect("bad.tsv")));
    writeln!(bad.lock().unwrap(), "file\treason\tvirtual_offset\tuncompressed_pos\tdata_bytes\treversed\ttree_seq\tmeta_query_seq\tmeta_query\tmeta_target\trecord_query\trecord_target\trecord_cigar_bytes").unwrap();
    std::thread::scope(|s| {
        for _ in 0..threads {
            s.spawn(|| loop {
                let fi = next.fetch_add(1, Ordering::Relaxed);
                if fi >= files.len() { break; }
                let path = &files[fi];
                let (text, blocks) = read_bgzf(path).unwrap_or_else(|e| panic!("{e}"));
                // cg:Z payload start (uncompressed) -> record, with impg's field walk (first field that starts with cg:Z:).
                let (mut recs, mut at, mut pos) = (Vec::new(), HashMap::new(), 0usize);
                for line in text.split(|&b| b == b'\n') {
                    let lstart = pos; pos += line.len() + 1;
                    if line.is_empty() { continue; }
                    let fields: Vec<&[u8]> = line.split(|&b| b == b'\t').collect();
                    let mut c = lstart;
                    let cg = fields.iter().find(|f| { if f.starts_with(b"cg:Z:") { c += 5; true } else { c += f.len() + 1; false } });
                    let g = |i: usize| std::str::from_utf8(fields[i]).unwrap().parse::<i64>().unwrap();
                    let cig = cg.map(|f| &f[5..]).unwrap_or(b"");
                    let (valid, qspan, tspan) = cigar_spans(cig);
                    if cg.is_some() { at.insert(c as u64, recs.len()); }
                    recs.push(Rec { len: cig.len(), qname: String::from_utf8_lossy(fields[0]).into(), qs: g(2), qe: g(3), tname: String::from_utf8_lossy(fields[5]).into(), ts: g(7), te: g(8), valid, qspan, tspan, fwd: 0, rev: 0 });
                }
                let mut counts: HashMap<&str, u64> = HashMap::new();
                let mut lines = Vec::new();
                for e in &by_file[fi] {
                    let m = &e.m; let rev = m.strand_and_data_offset & REVERSED_BIT != 0;
                    let voff = m.strand_and_data_offset & !(STRAND_BIT | REVERSED_BIT);
                    let (coff, w) = (voff >> 16, voff & 0xffff);
                    let mut upos = None;
                    let reason = match blocks.get(&coff) {
                        None => "offset_not_block_start",
                        Some(&(_, usz)) if w > usz => "offset_beyond_block",
                        Some(&(u0, _)) => { upos = Some(u0 + w); match at.get(&(u0 + w)) {
                            None => "not_a_cigar_start",
                            Some(&ri) => { let rc = &mut recs[ri];
                                let (mq, mt) = (name(m.query_id), name(e.tree));
                                let (tq, tt) = if rev { (mt, mq) } else { (mq, mt) };
                                let (qs, qe, ts, te) = if rev { (m.target_start, m.target_end, m.query_start, m.query_end) } else { (m.query_start, m.query_end, m.target_start, m.target_end) };
                                if rc.len != m.data_bytes { "cigar_length_differs" }
                                else if rc.qname != tq || rc.tname != tt { "sequence_names_differ" }
                                else if (rc.qs, rc.qe, rc.ts, rc.te) != (qs as i64, qe as i64, ts as i64, te as i64) { "coordinates_differ" }
                                else if !rc.valid || rc.qspan != rc.qe - rc.qs || rc.tspan != rc.te - rc.ts { "cigar_spans_differ_from_record" }
                                else { if rev { rc.rev += 1 } else { rc.fwd += 1 }; "ok" } } } } };
                    *counts.entry(reason).or_default() += 1;
                    if reason != "ok" {
                        let rr = upos.and_then(|u| at.get(&u)).map(|&ri| format!("{}:{}-{}\t{}:{}-{}\t{}", recs[ri].qname, recs[ri].qs, recs[ri].qe, recs[ri].tname, recs[ri].ts, recs[ri].te, recs[ri].len)).unwrap_or(".\t.\t.".into());
                        lines.push(format!("{path}\t{reason}\t{voff}\t{}\t{}\t{rev}\t{}\t{}\t{}-{}\t{}-{}\t{rr}", upos.map(|u| u.to_string()).unwrap_or(".".into()), m.data_bytes, name(e.tree), name(m.query_id), m.query_start, m.query_end, m.target_start, m.target_end));
                    }
                }
                let (mut no_fwd, mut extra, mut no_rev) = (0u64, 0u64, 0u64);
                for rc in &recs { if rc.fwd == 0 { no_fwd += 1 } if rc.fwd > 1 || rc.rev > 1 { extra += 1 } if rc.rev == 0 && rc.qname != rc.tname { no_rev += 1 } }
                let ok = counts.get("ok").copied().unwrap_or(0);
                let bad_n: u64 = counts.iter().filter(|(k, _)| **k != "ok").map(|(_, v)| v).sum();
                let detail: Vec<String> = { let mut v: Vec<_> = counts.iter().filter(|(k, _)| **k != "ok").map(|(k, v)| format!("{k}={v}")).collect(); v.sort(); v };
                { let mut b = bad.lock().unwrap(); for l in &lines { writeln!(b, "{l}").unwrap(); } }
                per_file.lock().unwrap().push(format!("{path}\t{}\t{}\t{ok}\t{bad_n}\t{no_fwd}\t{no_rev}\t{extra}\t{}", recs.len(), by_file[fi].len(), if detail.is_empty() { ".".into() } else { detail.join(",") }));
                if bad_n > 0 || no_fwd > 0 { log(&t0, format!("{path}: records {}, entries {}, ok {ok}, bad {bad_n} ({}), records without forward entry {no_fwd}", recs.len(), by_file[fi].len(), detail.join(","))); }
            });
        }
    });
    let mut pf = per_file.into_inner().unwrap(); pf.sort();
    let mut w = BufWriter::new(File::create(format!("{out}.per_file.tsv")).expect("per_file.tsv"));
    writeln!(w, "file\trecords\tentries\tok\tbad\trecords_without_forward_entry\trecords_without_reversed_entry\trecords_with_extra_entries\tbad_reasons").unwrap();
    let (mut tr, mut te, mut tok, mut tbad, mut tnf, mut tnr, mut tx, mut fbad) = (0u64, 0u64, 0u64, 0u64, 0u64, 0u64, 0u64, 0u64);
    for l in &pf {
        writeln!(w, "{l}").unwrap();
        let v: Vec<u64> = l.split('\t').skip(1).take(7).map(|x| x.parse().unwrap()).collect();
        tr += v[0]; te += v[1]; tok += v[2]; tbad += v[3]; tnf += v[4]; tnr += v[5]; tx += v[6]; if v[3] > 0 || v[4] > 0 { fbad += 1 }
    }
    bad.lock().unwrap().flush().unwrap();
    log(&t0, format!("TOTAL files {}, records {tr}, entries {te} (+{bad_file_index} with a file index beyond the list), ok {tok}, bad {tbad}, records without forward entry {tnf}, without reversed entry {tnr}, with extra entries {tx}, files with problems {fbad}", pf.len()));
}
