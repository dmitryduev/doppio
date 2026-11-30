//! The other side of the proposals contract, without the terminal: read a proposals file with the
//! Rust reader (`doppio::proposals`), check that every request is one the planner takes, and,
//! given an id, write the decision file as `crema --proposals` does when the scientist chooses a
//! proposal as it stands.
//!
//! ```text
//! cargo run -p doppio-py --example decide -- plans.json            # list and check
//! cargo run -p doppio-py --example decide -- plans.json b 2026-11-23T10:00:00
//! ```

use doppio::doppio_core::{Error, Result};
use doppio::proposals::{Decision, Proposals, RequestSpec, VERSION};

fn main() -> Result<()> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let path = args.first().ok_or_else(|| Error::Other("usage: decide PROPOSALS [ID DECIDED-UTC]".into()))?;
    let file = Proposals::load(path)?;
    println!("{}: {} proposals by {} ({})", file.question, file.proposals.len(), file.author, file.created);
    for p in &file.proposals {
        let r = p.request.to_request()?;
        let array = r.network.clone().unwrap_or_else(|| format!("{} stations", r.stations.len()));
        println!("  {}  {}  [{} .. {}, {array}, {} claims]", p.id, p.title, r.from, r.to, p.claims.len());
    }
    if let [_, id, decided] = args.as_slice() {
        let chosen =
            file.proposals.iter().find(|p| &p.id == id).ok_or_else(|| Error::Missing(format!("proposal {id}")))?;
        let decision = Decision {
            version: VERSION,
            chosen: Some(id.clone()),
            edited: false,
            request: RequestSpec::from_request(&chosen.request.to_request()?),
            vex: None,
            decided: decided.clone(),
            note: None,
        };
        decision.save(Decision::path_for(path))?;
        println!("wrote {}", Decision::path_for(path).display());
    }
    Ok(())
}
