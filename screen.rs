// Rust implementations of screen.

#[allow(non_snake_case)]
#[derive(Clone, Debug, Default)]
pub struct ScrRefs {
    pub libraries: Vec<String>,
    pub libraryOf: Vec<i64>,
}

#[allow(non_snake_case)]
#[derive(Clone, Debug, Default)]
pub struct ScrCounts {
    pub fragments: i64,
    pub noHits: i64,
    pub unmapped: Vec<i64>,
    pub oneHitOneLibrary: Vec<i64>,
    pub multipleHitsOneLibrary: Vec<i64>,
    pub oneHitMultipleLibraries: Vec<i64>,
    pub multipleHitsMultipleLibraries: Vec<i64>,
}

pub fn scr_refs(names: &Vec<String>, libs: &Vec<(String, Vec<String>)>) -> ScrRefs {
    let mut of: std::collections::HashMap<&str, i64> = std::collections::HashMap::new();
    for (i, (lib, seqs)) in libs.iter().enumerate() {
        for s in seqs {
            if let Some(prev) = of.insert(s.as_str(), i as i64) {
                if prev != i as i64 {
                    panic!("screenRefs: sequence '{}' is in libraries '{}' and '{}'", s, libs[prev as usize].0, lib);
                }
            }
        }
    }
    ScrRefs { libraries: libs.iter().map(|l| l.0.clone()).collect(), libraryOf: names.iter().map(|n| of.get(n.as_str()).copied().unwrap_or(-1)).collect() }
}

fn scr_empty(n: usize) -> ScrCounts {
    ScrCounts {
        unmapped: vec![0; n],
        oneHitOneLibrary: vec![0; n],
        multipleHitsOneLibrary: vec![0; n],
        oneHitMultipleLibraries: vec![0; n],
        multipleHitsMultipleLibraries: vec![0; n],
        ..Default::default()
    }
}

pub fn scr_counts(_anchor: i64, refs: &ScrRefs, xs: &Vec<BioFragHits>) -> ScrCounts {
    let n = refs.libraries.len();
    let mut c = scr_empty(n);
    let mut per = vec![0i64; n];
    for f in xs {
        c.fragments += 1;
        per.iter_mut().for_each(|x| *x = 0);
        let mut seen: Vec<i64> = Vec::new();
        for h in &f.hits {
            let l = refs.libraryOf.get(h.tx as usize).copied().unwrap_or(-1);
            if l >= 0 && !seen.contains(&h.tx) {
                seen.push(h.tx);
                per[l as usize] += 1;
            }
        }
        let libs = per.iter().filter(|&&k| k > 0).count();
        if libs == 0 {
            c.noHits += 1;
        }
        for (i, &k) in per.iter().enumerate() {
            match (k, libs) {
                (0, _) => c.unmapped[i] += 1,
                (1, 1) => c.oneHitOneLibrary[i] += 1,
                (_, 1) => c.multipleHitsOneLibrary[i] += 1,
                (1, _) => c.oneHitMultipleLibraries[i] += 1,
                _ => c.multipleHitsMultipleLibraries[i] += 1,
            }
        }
    }
    c
}

fn scr_add(a: &[i64], b: &[i64]) -> Vec<i64> {
    let mut v = vec![0; a.len().max(b.len())];
    for (i, x) in a.iter().enumerate() {
        v[i] += x;
    }
    for (i, x) in b.iter().enumerate() {
        v[i] += x;
    }
    v
}

pub fn scr_merge(a: &ScrCounts, b: &ScrCounts) -> ScrCounts {
    ScrCounts {
        fragments: a.fragments + b.fragments,
        noHits: a.noHits + b.noHits,
        unmapped: scr_add(&a.unmapped, &b.unmapped),
        oneHitOneLibrary: scr_add(&a.oneHitOneLibrary, &b.oneHitOneLibrary),
        multipleHitsOneLibrary: scr_add(&a.multipleHitsOneLibrary, &b.multipleHitsOneLibrary),
        oneHitMultipleLibraries: scr_add(&a.oneHitMultipleLibraries, &b.oneHitMultipleLibraries),
        multipleHitsMultipleLibraries: scr_add(&a.multipleHitsMultipleLibraries, &b.multipleHitsMultipleLibraries),
    }
}

pub fn scr_text(refs: &ScrRefs, c: &ScrCounts) -> String {
    use std::fmt::Write;
    let n = c.fragments;
    let pct = |x: i64| if n > 0 { 100.0 * x as f64 / n as f64 } else { 0.0 };
    let mut s = String::from("#Fastq_screen version: bioscreen\t#Aligner: salmon\t#Reads in subset: ");
    let _ = writeln!(s, "{}", n);
    s.push_str("Genome\t#Reads_processed\t#Unmapped\t%Unmapped\t#One_hit_one_genome\t%One_hit_one_genome\t#Multiple_hits_one_genome\t%Multiple_hits_one_genome\t#One_hit_multiple_genomes\t%One_hit_multiple_genomes\tMultiple_hits_multiple_genomes\t%Multiple_hits_multiple_genomes\n");
    let get = |v: &Vec<i64>, i: usize| v.get(i).copied().unwrap_or(0);
    for (i, lib) in refs.libraries.iter().enumerate() {
        let cols = [get(&c.unmapped, i), get(&c.oneHitOneLibrary, i), get(&c.multipleHitsOneLibrary, i), get(&c.oneHitMultipleLibraries, i), get(&c.multipleHitsMultipleLibraries, i)];
        let _ = write!(s, "{}\t{}", lib, n);
        for k in cols {
            let _ = write!(s, "\t{}\t{:.2}", k, pct(k));
        }
        s.push('\n');
    }
    let _ = writeln!(s, "\n%Hit_no_genomes: {:.2}", pct(c.noHits));
    s
}
