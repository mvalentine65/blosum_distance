//! Arrays of mutually exclusive modules, and which stretches of the genome belong to a row's other modules (others): a row
//! searches for its own missing exons, and borrows them, only where no other module lies.

use std::collections::{HashMap, HashSet};

use super::chain::{Chain, ChainExon, SRC_INPUT};

/// nodes two exons' starts (or ends) may differ by and still open (close) the same kind of module
const SLACK: i64 = 5;
/// nt next to a shared exon that stay open: its own splice site is read there (Params w_in, and the site's flank)
const EDGE: i64 = 100;
/// modules an array needs
const MIN_PARTS: usize = 4;

/// One module: its exons, and the rows that hold it (row, index of its first exon).
#[derive(Clone, Debug)]
pub struct Part {
    pub ex: Vec<ChainExon>,
    pub rows: Vec<(usize, usize)>,
}

pub struct Array {
    pub first: ChainExon, // the shared exon before the modules, and the one after
    pub last: ChainExon,
    pub parts: Vec<Part>, // in gene order
}

/// Per row, the stretches of the genome that belong to the other modules of its arrays: from where the next module begins
/// to the shared exon after the array, and from the shared exon before it to the end of the module before. Only on a side
/// where the modules' own nodes reach the shared exon, be it most of them or as many as an array needs (the rest lack their
/// own last or first exon): else the rows may lack an exon all modules share, and nothing is closed.
/// An exon several modules hold is no module's own. The shared exon's own splice site stays open (EDGE).
pub fn others(cs: &[Chain]) -> Vec<Vec<(i64, i64)>> {
    let mut out = vec![Vec::new(); cs.len()];
    let mut groups: HashMap<(&str, &str, u8), Vec<usize>> = HashMap::new();
    for (i, c) in cs.iter().enumerate() {
        if c.passive || c.ex.len() < 3 { continue; }
        groups.entry((c.model.as_str(), c.scaffold.as_str(), c.strand)).or_default().push(i);
    }
    for v in groups.into_values().filter(|v| v.len() >= MIN_PARTS) {
        for mut a in arrays(cs, &v) {
            // an exon several modules hold is shared, not any module's own: a row lacking it must still find it
            let mut held: HashMap<(i64, i64), usize> = HashMap::new();
            for x in a.parts.iter().flat_map(|p| &p.ex) { *held.entry((x.start, x.end)).or_default() += 1; }
            for p in a.parts.iter_mut() { p.ex.retain(|x| held[&(x.start, x.end)] == 1); }
            a.parts.retain(|p| !p.ex.is_empty());
            let plus = cs[v[0]].strand == b'+';
            let Some(k1) = mode(a.parts.iter().map(|p| p.ex[0].k1)) else { continue };
            let Some(k2) = mode(a.parts.iter().map(|p| p.ex[p.ex.len() - 1].k2)) else { continue };
            // small exons are often missing from most rows: the usual node is then not where a whole module begins or ends
            let near = |x: i64, y: i64| (x - y).abs() <= SLACK;
            let meets = |y: i64, at: fn(&Part) -> i64| a.parts.iter().filter(|p| near(at(p), y)).count() >= MIN_PARTS;
            let (b1, b2) = (a.first.k2 + 1, a.last.k1 - 1);
            let to_first = b1 >= k1 - SLACK || meets(b1, |p| p.ex[0].k1);
            let to_last = b2 <= k2 + SLACK || meets(b2, |p| p.ex[p.ex.len() - 1].k2);
            // modules that fill the same nodes; without enough of them the rows are paralogs, not one gene's alternatives
            let full = a.parts.iter().filter(|p| {
                let (q1, q2) = (p.ex[0].k1, p.ex[p.ex.len() - 1].k2);
                (near(q1, k1) || to_first && near(q1, b1)) && (near(q2, k2) || to_last && near(q2, b2))
            }).count();
            if full < MIN_PARTS || 2 * full < a.parts.len() { continue; }
            // walking the gene, positions rise on '+': flip '-' so one rule serves both
            let f = |x: &ChainExon| if plus { (x.start, x.end) } else { (-x.end, -x.start) };
            let (p, n) = (f(&a.first).1 + 1, f(&a.last).0 - 1);
            for m in &a.parts {
                let me = f(anchor(m));
                let (mut next, mut prev): (Option<i64>, Option<i64>) = (None, None);
                let (mut end, mut start) = (n - EDGE, p + EDGE); // or up to the module nearest the shared exon
                for q in &a.parts {
                    let s = f(anchor(q));
                    if s.0 > me.1 && bounds(q, m, k1, false) {
                        for x in q.ex.iter().map(|x| f(x)).filter(|x| x.0 > me.1) {
                            next = Some(next.map_or(x.0, |v| v.min(x.0)));
                            end = end.max(x.1);
                        }
                    } else if s.1 < me.0 && bounds(q, m, k1, true) {
                        for x in q.ex.iter().map(|x| f(x)).filter(|x| x.1 < me.0) {
                            prev = Some(prev.map_or(x.1, |v| v.max(x.1)));
                            start = start.min(x.0);
                        }
                    }
                }
                let mut w = Vec::new();
                if let Some(s) = next.filter(|_| to_last) { w.push((s, end)); }
                if let Some(e) = prev.filter(|_| to_first) { w.push((start, e)); }
                for (x, y) in w.into_iter().filter(|x| x.0 <= x.1) {
                    for &(r, _) in &m.rows { out[r].push(if plus { (x, y) } else { (-y, -x) }); }
                }
            }
        }
    }
    out
}

pub fn anchor(p: &Part) -> &ChainExon {
    p.ex.iter().max_by_key(|x| (x.src == SRC_INPUT, x.end - x.start, std::cmp::Reverse(x.start))).unwrap()
}

/// Whether q, before or after p in the array, is another module than p. It is when it begins a module (k1: the node they begin
/// at) or adds no node on the side p could lack: a piece that does may be the rest of p itself, held by another row.
fn bounds(q: &Part, p: &Part, k1: i64, before: bool) -> bool {
    let (mut p1, mut p2) = (i64::MAX, 0);
    for x in p.ex.iter().filter(|x| x.src == SRC_INPUT) { p1 = p1.min(x.k1); p2 = p2.max(x.k2); }
    if p2 == 0 { (p1, p2) = (p.ex[0].k1, p.ex[p.ex.len() - 1].k2); }
    let begins = q.ex[0].k1 <= k1 + 3 * SLACK;
    let (q1, q2) = (q.ex[0].k1, q.ex[q.ex.len() - 1].k2);
    begins || if before { q1 >= p1 - SLACK || q2 >= p2 - SLACK } else { q2 <= p2 + SLACK }
}

/// The part of gs..ge that lies in `w` (others of one row), if any.
pub fn within(w: &[(i64, i64)], gs: i64, ge: i64) -> Option<(i64, i64)> {
    w.iter().map(|x| (x.0.max(gs), x.1.min(ge))).filter(|x| x.0 <= x.1).reduce(|a, b| (a.0.min(b.0), a.1.max(b.1)))
}

type Key = ((i64, i64), (i64, i64));

/// The arrays of a gene family member: rows (indices into cs, same model, scaffold and strand) that agree before and after a
/// stretch and hold different exons on the same nodes in it.
pub fn arrays(cs: &[Chain], rows: &[usize]) -> Vec<Array> {
    let mut slots: HashMap<Key, HashMap<Vec<(i64, i64)>, Vec<(usize, usize)>>> = HashMap::new();
    let id = |x: &ChainExon| (x.start, x.end);
    let at: Vec<HashMap<(i64, i64), usize>> = rows.iter().map(|&r| cs[r].ex.iter().enumerate().map(|(j, x)| (id(x), j)).collect()).collect();
    for u in 0..rows.len() {
        for v in u + 1..rows.len() {
            let (p, q) = (&cs[rows[u]].ex, &cs[rows[v]].ex);
            let mut last: Option<(usize, usize)> = None;
            for (j, x) in p.iter().enumerate() {
                let Some(&k) = at[v].get(&id(x)) else { continue };
                if let Some((j0, k0)) = last {
                    if k > k0 + 1 && j > j0 + 1 {
                        let (a, b) = (&p[j0 + 1..j], &q[k0 + 1..k]);
                        let (a1, a2) = (a[0].k1, a[a.len() - 1].k2);
                        let (b1, b2) = (b[0].k1, b[b.len() - 1].k2);
                        let apart = a.iter().all(|x| b.iter().all(|y| x.end < y.start || y.end < x.start));
                        if apart && 2 * (a2.min(b2) - a1.max(b1) + 1) > (a2 - a1).min(b2 - b1) + 1 {
                            let s = slots.entry((id(&p[j0]), id(x))).or_default();
                            for (ex, r, f) in [(a, rows[u], j0 + 1), (b, rows[v], k0 + 1)] {
                                let e = s.entry(ex.iter().map(id).collect()).or_default();
                                if !e.contains(&(r, f)) { e.push((r, f)); }
                            }
                        }
                    }
                }
                if last.is_none_or(|l| k > l.1) { last = Some((j, k)); }
            }
        }
    }
    let mut v: Vec<(Key, HashMap<Vec<(i64, i64)>, Vec<(usize, usize)>>)> = slots.into_iter().filter(|s| s.1.len() >= MIN_PARTS).collect();
    v.sort_by_key(|(k, s)| (std::cmp::Reverse(s.len()), *k));
    // a slot that opens or closes on an exon of a larger array's module is an artefact of modules that share it
    let mut used: HashSet<(i64, i64)> = HashSet::new();
    let mut out = Vec::new();
    for ((a, b), s) in v {
        if used.contains(&a) || used.contains(&b) || s.keys().flatten().any(|x| used.contains(x)) { continue; }
        used.extend(s.keys().flatten().copied());
        let mut parts: Vec<Part> = s.into_iter().map(|(k, mut rows)| {
            rows.sort();
            let (r, f) = rows[0];
            Part { ex: cs[r].ex[f..f + k.len()].to_vec(), rows }
        }).collect();
        let (r, f) = parts[0].rows[0];
        let n = parts[0].ex.len();
        let plus = cs[r].strand == b'+';
        parts.sort_by_key(|p| if plus { (p.ex[0].start, p.ex[p.ex.len() - 1].end) } else { (-p.ex[0].end, -p.ex[p.ex.len() - 1].start) });
        out.push(Array { first: cs[r].ex[f - 1], last: cs[r].ex[f + n], parts });
    }
    out.sort_by_key(|a| (a.first.start, a.last.start));
    out
}

fn mode<T: Copy + Ord + std::hash::Hash>(v: impl Iterator<Item = T>) -> Option<T> {
    let mut n: HashMap<T, usize> = HashMap::new();
    for x in v { *n.entry(x).or_default() += 1; }
    n.into_iter().max_by_key(|&(x, c)| (c, x)).map(|x| x.0)
}

#[cfg(test)]
#[path = "../tests/genome_arrays.rs"]
mod tests;
