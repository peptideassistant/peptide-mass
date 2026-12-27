use peptide_mass::{Options, Peptide};
use std::process::ExitCode;

const USAGE: &str = "usage: peptide-mass SEQUENCE [--acetyl] [--amide] [--disulfides N]";

fn run() -> Result<String, String> {
    let mut sequence = None;
    let mut options = Options::default();
    let mut args = std::env::args().skip(1);
    while let Some(arg) = args.next() {
        match arg.as_str() {
            "-h" | "--help" => return Ok(USAGE.into()),
            "--acetyl" => options.acetyl = true,
            "--amide" => options.amide = true,
            "--disulfides" => {
                options.disulfides = args.next().and_then(|n| n.parse().ok()).ok_or("--disulfides needs a number")?;
            }
            _ if arg.starts_with('-') => return Err(format!("unknown option {arg}")),
            _ if sequence.is_some() => return Err("give one sequence".into()),
            _ => sequence = Some(arg),
        }
    }
    let sequence = sequence.ok_or("give one sequence")?;
    let peptide = Peptide::new(&sequence, options).map_err(|e| e.to_string())?;
    let mut lines = vec![
        format!("Formula            {}", peptide.formula()),
        format!("Average mass       {:.3} g/mol", peptide.average_mass()),
        format!("Monoisotopic mass  {:.5} Da", peptide.monoisotopic_mass()),
    ];
    for charge in 1..=3 {
        lines.push(format!("{:<19}{:.4}", format!("[M+{charge}H]{charge}+"), peptide.mz(charge)));
    }
    Ok(lines.join("\n"))
}

fn main() -> ExitCode {
    match run() {
        Ok(text) => {
            println!("{text}");
            ExitCode::SUCCESS
        }
        Err(problem) => {
            eprintln!("{USAGE}\npeptide-mass: {problem}");
            ExitCode::from(2)
        }
    }
}
