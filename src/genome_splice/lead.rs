//! Lead exons: a row whose first exon opens on an acceptor, with no start codon
//! of its own, takes the exon 1 a splice-signal search finds upstream. The lead
//! exon starts at the farthest in-frame ATG before a stop, ends on the best
//! donor within LEAD_WINDOW, completes the codon split across its intron, and
//! is about as long as the model nodes the row lacks (gate::lead_fits).

use super::chain::{left_bound, right_bound, Chain, ChainExon, SRC_LEAD, SRC_TRAIL};
use super::gate::{keep_lead, lead_fits, lead_opens, LEAD_MAX_NT, LEAD_MIN_INTRON, LEAD_WINDOW};
use super::orf::tandem_array;
use super::{ref_lead, ref_trail};
use super::run::par_map;
use super::refine::Refine;
use super::sites::{site_scores, translate, AccTable, Code};
use std::collections::HashMap;
use std::fmt::Write as _;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Lead {
    /// genomic span of the lead exon
    pub start: i64,
    pub end: i64,
    /// first base of its start codon, coding orientation
    pub atg: i64,
    pub donor: f64,
    pub acceptor: f64,
    pub intron: i64,
}

fn comp(b: u8) -> u8 {
    match b { b'A' => b'T', b'T' => b'A', b'C' => b'G', b'G' => b'C', _ => b'N' }
}

/// The lead exon of a first exon whose 5' base is `five`, its first full codon
/// `f` bases in. `bound`: the nearest base of another exon upstream (0 or
/// len + 1 when none); neither the lead exon nor its intron reaches it.
pub fn find_lead(code: Code, sq: &[u8], plus: bool, five: i64, f: i64, bound: i64, acc: &AccTable) -> Option<Lead> {
    let l = sq.len() as i64;
    // genomic position u bases upstream of five, and the base there on the gene strand
    let pos = |u: i64| if plus { five - u } else { five + u };
    let up = |u: i64| -> u8 {
        let p = pos(u);
        if p < 1 || p > l { return b'N'; }
        let b = sq[(p - 1) as usize].to_ascii_uppercase();
        if plus { b } else { comp(b) }
    };
    let down = |k: i64| -> u8 { up(-k) };
    if up(2) != b'A' || up(1) != b'G' { return None; }
    let acceptor = site_scores(sq, plus, five, five, acc).1;
    if !lead_opens(acceptor) { return None; }
    if down(0) == b'A' && down(1) == b'T' && down(2) == b'G' { return None; }
    let inside = |u: i64| { let p = pos(u); p >= 1 && p <= l && if plus { p > bound } else { p < bound } };
    // bases of the split codon the lead exon holds, then the first exon's
    let r = (3 - f.rem_euclid(3)) % 3;
    let tail: Vec<u8> = (0..(3 - r) % 3).map(down).collect();
    let mut best: Option<Lead> = None;
    // ue: the lead exon's last base, u bases upstream; its intron is ue - 1 long
    for ue in (LEAD_MIN_INTRON + 1)..=LEAD_WINDOW {
        if !inside(ue) { break; }
        if up(ue - 1) != b'G' || !matches!(up(ue - 2), b'T' | b'C') { continue; }
        if r > 0 {
            let mut c = [0u8; 3];
            for (i, x) in ((ue..ue + r).rev().map(up).chain(tail.iter().copied())).enumerate() { c[i] = x; }
            if translate(code, &c) == b'*' { continue; }
        }
        // codons upstream of the split one: the farthest ATG before a stop
        let (mut cs, mut atg) = (ue + r + 2, None);
        while cs - ue < LEAD_MAX_NT && inside(cs) {
            let c = [up(cs), up(cs - 1), up(cs - 2)];
            if translate(code, &c) == b'*' { break; }
            if &c == b"ATG" { atg = Some(cs); }
            cs += 3;
        }
        let Some(us) = atg else { continue };
        let donor = site_scores(sq, plus, pos(ue), five, acc).0;
        if !keep_lead(donor) { continue; }
        // the best donor; the nearer of two that tie
        if best.is_some_and(|b| donor <= b.donor) { continue; }
        let (a, b) = (pos(us), pos(ue));
        if tandem_array(&sq[(a.min(b) - 1) as usize..a.max(b) as usize]).is_some() { continue; }
        best = Some(Lead { start: a.min(b), end: a.max(b), atg: a, donor, acceptor, intron: ue - 1 });
    }
    best
}

/// The row's protein from genomic base `from` (a codon's first), its exons at their refined spans, up to a stop or `most`.
fn row_protein(code: Code, c: &Chain, rf: &Refine, i: usize, sq: &[u8], from: i64, most: usize) -> Vec<u8> {
    let plus = c.strand == b'+';
    let mut nt: Vec<u8> = Vec::new();
    for j in 0..c.ex.len() {
        let (mut a, mut b) = rf.span(c, i, j);
        if j == 0 { if plus { a = from } else { b = from } }
        if a < 1 || b > sq.len() as i64 || a > b { break; }
        let s = &sq[(a - 1) as usize..b as usize];
        if plus { nt.extend(s.iter().map(|x| x.to_ascii_uppercase())) } else { nt.extend(s.iter().rev().map(|x| comp(x.to_ascii_uppercase()))) }
        if nt.len() >= 3 * most { break; }
    }
    nt.chunks_exact(3).map(|x| translate(code, x)).take_while(|&a| a != b'*').take(most).collect()
}

/// The exon 1 the row's references choose and the first exon's 5' base it joins at, or no exon and the start codon
/// inside the first exon; the margin and bits.
#[allow(clippy::too_many_arguments)]
fn ref_lead_of(code: Code, c: &Chain, rf: &Refine, i: usize, sq: &[u8], five: i64, bound: i64, refs: &[&[u8]], acc: &AccTable) -> Option<(Option<Lead>, i64, f64, f64, f64)> {
    let plus = c.strand == b'+';
    let l = sq.len() as i64;
    let (a, b) = rf.span(c, i, 0);
    let f = if plus { c.ex[0].codon - five } else { five - c.ex[0].codon }.rem_euclid(3);
    // the window, on the coding strand; gen: the genomic base of an offset in it
    let (lo, hi) = if plus { ((five - ref_lead::REACH).max(bound + 1).max(1), b) } else { (a, (five + ref_lead::REACH).min(bound - 1).min(l)) };
    if lo > hi || lo < 1 || hi > l { return None; }
    let s = &sq[(lo - 1) as usize..hi as usize];
    let win: Vec<u8> = if plus { s.iter().map(|x| x.to_ascii_uppercase()).collect() } else { s.iter().rev().map(|x| comp(x.to_ascii_uppercase())).collect() };
    let gen = |k: usize| if plus { lo + k as i64 } else { hi - k as i64 };
    let cod = if plus { five + f - lo } else { hi - (five - f) };
    let len = b - a + 1 - f;
    if cod < 0 || len < 12 { return None; }
    let prot = row_protein(code, c, rf, i, sq, if plus { five + f } else { five - f }, 150);
    let x = ref_lead::find(code, &win, cod as usize, len as usize, &prot, refs, acc)?;
    if x.donor_end == 0 { return Some((None, gen(x.atg), x.margin, x.bits, x.id)); }
    let (atg, end) = (gen(x.atg), gen(x.donor_end));
    let ld = Lead { start: atg.min(end), end: atg.max(end), atg, donor: x.donor, acceptor: x.acceptor, intron: (x.five - x.donor_end - 1) as i64 };
    if tandem_array(&sq[(ld.start - 1) as usize..ld.end as usize]).is_some() { return None; }
    Some((Some(ld), gen(x.five), x.margin, x.bits, x.id))
}

/// The row's protein up to its last exon's last whole codon, whose last genomic base is `to`: at most `most` residues,
/// from the last stop on.
fn row_tail(code: Code, c: &Chain, rf: &Refine, i: usize, sq: &[u8], to: i64, most: usize) -> Vec<u8> {
    let plus = c.strand == b'+';
    let n = c.ex.len();
    // the coding strand from the end back
    let mut nt: Vec<u8> = Vec::new();
    for j in (0..n).rev() {
        let (mut a, mut b) = rf.span(c, i, j);
        if j + 1 == n { if plus { b = to } else { a = to } }
        if a < 1 || b > sq.len() as i64 || a > b { break; }
        let s = &sq[(a - 1) as usize..b as usize];
        if plus { nt.extend(s.iter().rev().map(|x| x.to_ascii_uppercase())) } else { nt.extend(s.iter().map(|x| comp(x.to_ascii_uppercase()))) }
        if nt.len() >= 3 * most { break; }
    }
    let mut p: Vec<u8> = nt.chunks_exact(3).map(|x| translate(code, &[x[2], x[1], x[0]])).take_while(|&a| a != b'*').take(most).collect();
    p.reverse();
    p
}

/// The further exon the row's references end with and the last exon's 3' base it joins at, or no exon and the last base
/// of the stop the last exon reads on to; the margin, bits and identity.
#[allow(clippy::too_many_arguments)]
fn ref_trail_of(code: Code, c: &Chain, rf: &Refine, i: usize, sq: &[u8], bound: i64, refs: &[&[u8]], acc: &AccTable) -> Option<(Option<(Lead, i64)>, i64, f64, f64, f64)> {
    let plus = c.strand == b'+';
    let l = sq.len() as i64;
    let (a, b) = rf.span(c, i, c.ex.len() - 1);
    let (lo, hi) = if plus { (a, (b + ref_lead::REACH).min(bound - 1).min(l)) } else { ((a - ref_lead::REACH).max(bound + 1).max(1), b) };
    if lo < 1 || hi > l || b - a < 11 || hi - lo < b - a { return None; }
    let s = &sq[(lo - 1) as usize..hi as usize];
    let win: Vec<u8> = if plus { s.iter().map(|x| x.to_ascii_uppercase()).collect() } else { s.iter().rev().map(|x| comp(x.to_ascii_uppercase())).collect() };
    let gen = |k: usize| if plus { lo + k as i64 } else { hi - k as i64 };
    let prot = row_tail(code, c, rf, i, sq, if plus { b } else { a }, 150);
    let x = ref_trail::find(code, &win, (b - a + 1) as usize, &prot, refs, acc)?;
    let stop = gen(x.stop);
    if x.first == 0 { return Some((None, stop, x.margin, x.bits, x.id)); }
    let first = gen(x.first);
    let e = Lead { start: first.min(stop), end: first.max(stop), atg: gen(x.first + x.split), donor: x.donor, acceptor: x.acceptor, intron: (x.first - x.three - 1) as i64 };
    if tandem_array(&sq[(e.start - 1) as usize..e.end as usize]).is_some() { return None; }
    Some((Some((e, gen(x.three))), stop, x.margin, x.bits, x.id))
}

/// Adds a lead exon to each row that earns one; rows of the log
/// (gene scaffold strand start end donor acceptor intron, and margin, bits and identity when the references chose it),
/// and the start codon inside the first exon and the stop the last exon reads on to that the references choose for a
/// row (gene: the first base, the last base). A row without a stop gets a trail exon the same way.
pub fn add_lead_exons(cs: &mut [Chain], rf: &Refine, genome: &HashMap<String, Vec<u8>>, code: Code, acc: &AccTable, refs: &HashMap<String, Vec<Vec<u8>>>, nodes: &HashMap<String, usize>, threads: usize) -> (String, HashMap<String, i64>, HashMap<String, i64>) {
    let mut iv: HashMap<String, Vec<(i64, i64)>> = HashMap::new();
    for c in cs.iter() {
        let v = iv.entry(c.scaffold.clone()).or_default();
        for e in &c.ex { v.push((e.start, e.end)); }
    }
    for v in iv.values_mut() { v.sort_by_key(|x| x.0); }
    // the first exon's 5' base, the frame it holds and the nearest exon of any row upstream, for a row that may gain an exon 1
    let open = |i: usize, c: &Chain| -> Option<(i64, i64, i64)> {
        if c.passive || c.flank_only || c.imx || c.ex.is_empty() || c.ex[0].src == SRC_LEAD || c.ex[0].codon == 0 { return None; }
        if rf.ex[i][0].start_g != 0 { return None; }
        let sq = genome.get(&c.scaffold)?;
        let plus = c.strand == b'+';
        let (a, b) = rf.span(c, i, 0);
        let five = if plus { a } else { b };
        let f = if plus { c.ex[0].codon - five } else { five - c.ex[0].codon };
        let ivs = &iv[&c.scaffold];
        Some((five, f, if plus { left_bound(ivs, a) } else { right_bound(ivs, b, sq.len() as i64 + 1) }))
    };
    // a row whose last exon has no stop: the nearest exon of any row downstream
    let open_end = |i: usize, c: &Chain| -> Option<i64> {
        let n = c.ex.len();
        if c.passive || c.flank_only || c.imx || n == 0 || c.ex[n - 1].src == SRC_TRAIL || rf.ex[i][n - 1].stop_g != 0 { return None; }
        let sq = genome.get(&c.scaffold)?;
        let plus = c.strand == b'+';
        let (a, b) = rf.span(c, i, n - 1);
        if a < 1 || b > sq.len() as i64 || b - a < 11 { return None; }
        let x: Vec<u8> = if plus { sq[(b - 3) as usize..b as usize].to_ascii_uppercase() } else { sq[(a - 1) as usize..(a + 2) as usize].iter().rev().map(|x| comp(x.to_ascii_uppercase())).collect() };
        if translate(code, &x) == b'*' { return None; }
        let ivs = &iv[&c.scaffold];
        Some(if plus { right_bound(ivs, b, sq.len() as i64 + 1) } else { left_bound(ivs, a) })
    };
    // the genome's own copies that start on ATG serve as references as well: a copy's nearest relatives are often its
    // neighbours. Not for the end, where neighbours often share a stop read by mistake from the same intron.
    let own: Vec<Option<Vec<u8>>> = {
        let cs = &*cs;
        par_map(if refs.is_empty() { 0 } else { cs.len() }, threads, |_| 1, |i, _| {
            let c = &cs[i];
            if c.passive || c.flank_only || c.imx || c.alt_of.is_some() || c.ex.is_empty() || c.ex[0].codon == 0 { return None; }
            let sq = genome.get(&c.scaffold)?;
            let (a, b) = rf.span(c, i, 0);
            let (five, cod) = if c.strand == b'+' { (a, c.ex[0].codon) } else { (b, c.ex[0].codon) };
            let f = if c.strand == b'+' { cod - five } else { five - cod }.rem_euclid(3);
            let p = row_protein(code, c, rf, i, sq, if c.strand == b'+' { five + f } else { five - f }, 400);
            (p.len() >= 100 && p[0] == b'M').then_some(p)
        })
    };
    // each model's references by the end they are whole at
    let mut heads: HashMap<&str, Vec<&[u8]>> = HashMap::new();
    let mut tails: HashMap<&str, Vec<&[u8]>> = HashMap::new();
    for (m, v) in refs {
        heads.insert(m, v.iter().filter(|p| p.first() == Some(&b'M')).map(|p| p.as_slice()).collect());
        tails.insert(m, v.iter().map(|p| p.as_slice()).collect());
    }
    for (c, p) in cs.iter().zip(&own) {
        if let (Some(p), Some(v)) = (p, heads.get_mut(c.model.as_str())) { v.push(p); }
    }
    let found: Vec<Option<(Option<Lead>, i64, f64, f64, f64)>> = {
        let cs = &*cs;
        par_map(cs.len(), threads, |_| 1, |i, _| {
            let (five, _, bound) = open(i, &cs[i])?;
            ref_lead_of(code, &cs[i], rf, i, &genome[&cs[i].scaffold], five, bound, heads.get(cs[i].model.as_str())?, acc)
        })
    };
    let ends: Vec<Option<(Option<(Lead, i64)>, i64, f64, f64, f64)>> = {
        let cs = &*cs;
        par_map(cs.len(), threads, |_| 1, |i, _| ref_trail_of(code, &cs[i], rf, i, genome.get(&cs[i].scaffold)?, open_end(i, &cs[i])?, tails.get(cs[i].model.as_str())?, acc))
    };
    let ms: Vec<i64> = cs.iter().map(|c| nodes.get(&c.model).copied().unwrap_or(0) as i64).collect();
    let (mut log, mut starts, mut stops) = (String::new(), HashMap::new(), HashMap::new());
    for (i, c) in cs.iter_mut().enumerate() {
        let start = open(i, c);
        match ends[i] {
            Some((None, stop, margin, bits, id)) => {
                stops.insert(c.gene.clone(), stop);
                let _ = writeln!(log, "{}\t{}\t{}\t{}\t{}\ton\t-\t0\t{:.1}\t{:.1}\t{:.2}", c.gene, c.scaffold, c.strand as char, stop, stop, margin, bits, id);
            }
            Some((Some((e, three)), _, margin, bits, id)) => {
                let k = ms[i] + 1;
                c.ex.push(ChainExon { start: e.start, end: e.end, k1: k, k2: k, src: SRC_TRAIL, codon: e.atg, bits: 0.0, run: false, owes: false, five: three });
                let _ = writeln!(log, "{}\t{}\t{}\t{}\t{}\ttrail:{}\t{}\t{}\t{:.1}\t{:.1}\t{:.2}", c.gene, c.scaffold, c.strand as char, e.start, e.end, e.donor, e.acceptor, e.intron, margin, bits, id);
            }
            None => {}
        }
        let Some((five, f, bound)) = start else { continue };
        let (sq, plus) = (&genome[&c.scaffold], c.strand == b'+');
        if let Some((None, atg, margin, bits, id)) = found[i] {
            starts.insert(c.gene.clone(), atg);
            let _ = writeln!(log, "{}\t{}\t{}\t{}\t{}\tinside\t-\t0\t{:.1}\t{:.1}\t{:.2}", c.gene, c.scaffold, c.strand as char, atg, atg, margin, bits, id);
            continue;
        }
        if let Some((Some(ld), five2, margin, bits, id)) = found[i] {
            c.ex.insert(0, ChainExon { start: ld.start, end: ld.end, k1: 0, k2: 0, src: SRC_LEAD, codon: ld.atg, bits: 0.0, run: false, owes: false, five: five2 });
            let _ = writeln!(log, "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.1}\t{:.1}\t{:.2}", c.gene, c.scaffold, c.strand as char, ld.start, ld.end, ld.donor, ld.acceptor, ld.intron, margin, bits, id);
            continue;
        }
        if c.ex.len() < 2 { continue; }
        let Some(ld) = find_lead(code, sq, plus, five, f, bound, acc) else { continue };
        if !lead_fits((ld.end - ld.start + 1) / 3, c.ex[0].k1 - c.klo) { continue; }
        c.ex.insert(0, ChainExon { start: ld.start, end: ld.end, k1: 0, k2: 0, src: SRC_LEAD, codon: ld.atg, bits: 0.0, run: false, owes: false, five: 0 });
        let _ = writeln!(log, "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}", c.gene, c.scaffold, c.strand as char, ld.start, ld.end, ld.donor, ld.acceptor, ld.intron);
    }
    (log, starts, stops)
}

#[cfg(test)]
#[path = "../tests/genome_lead.rs"]
mod tests;
