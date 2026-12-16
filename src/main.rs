//! Aggregate normalized per-fragment SNV observations. No fetal genotype inference.
use std::{
    collections::BTreeMap,
    env,
    fs::File,
    io::{self, BufRead, BufReader, BufWriter, Write},
    process,
};
const HEADER: &str = "site\tfragment\tallele\tlength\tmapq\tbaseq";
const OUT: &str =
    "site\tref_count\talt_count\tother_count\tref_length_sum\talt_length_sum\tref_short\talt_short";
fn run() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = env::args().collect();
    if args.len() != 6 {
        return Err("usage: cfguard INPUT.tsv OUTPUT.tsv MIN_MAPQ MIN_BASEQ SHORT_CUTOFF".into());
    }
    let mq: u32 = args[3].parse()?;
    let bq: u32 = args[4].parse()?;
    let short: u32 = args[5].parse()?;
    if mq > 254 || bq > 93 || short == 0 {
        return Err("invalid filter threshold".into());
    }
    let reader = BufReader::new(File::open(&args[1])?);
    let mut rows = reader.lines();
    if rows.next().transpose()?.as_deref() != Some(HEADER) {
        return Err("invalid observation header".into());
    }
    let mut sites: BTreeMap<String, [u64; 7]> = BTreeMap::new();
    let mut previous = (String::new(), String::new());
    for (i, line) in rows.enumerate() {
        let line = line?;
        let f: Vec<&str> = line.split('\t').collect();
        let invalid = || {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("invalid or unsorted observation at line {}", i + 2),
            )
        };
        if f.len() != 6 || f[0].is_empty() || f[1].is_empty() {
            return Err(invalid().into());
        }
        let key = (f[0].to_owned(), f[1].to_owned());
        if key <= previous {
            return Err(invalid().into());
        }
        previous = key;
        let length: u32 = f[3].parse().map_err(|_| invalid())?;
        let mapq: u32 = f[4].parse().map_err(|_| invalid())?;
        let baseq: u32 = f[5].parse().map_err(|_| invalid())?;
        if length == 0
            || length > 10000
            || mapq > 255
            || baseq > 93
            || !["R", "A", "O"].contains(&f[2])
        {
            return Err(invalid().into());
        }
        let s = sites.entry(f[0].to_owned()).or_default();
        if mapq == 255 || mapq < mq || baseq < bq {
            continue;
        }
        match f[2] {
            "R" => {
                s[0] += 1;
                s[3] += length as u64;
                s[5] += (length < short) as u64;
            }
            "A" => {
                s[1] += 1;
                s[4] += length as u64;
                s[6] += (length < short) as u64;
            }
            _ => s[2] += 1,
        }
    }
    // Open output only after full validation, preserving existing files on input failure.
    let mut out = BufWriter::new(File::create(&args[2])?);
    writeln!(out, "{}", OUT)?;
    for (site, s) in sites {
        writeln!(
            out,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            site, s[0], s[1], s[2], s[3], s[4], s[5], s[6]
        )?;
    }
    out.flush()?;
    Ok(())
}
fn main() {
    if let Err(e) = run() {
        eprintln!("cfguard: {}", e);
        process::exit(2);
    }
}
