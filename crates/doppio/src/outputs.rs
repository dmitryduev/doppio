//! The check that nothing is written over a file that was read.

use std::path::{Component, Path, PathBuf};

use doppio_core::{Error, Result};

/// Where a path leads: symlinks and `..` resolved as far as it exists, what does not exist yet
/// appended as written.
fn resolve(path: &Path) -> Result<PathBuf> {
    let mut out = PathBuf::new();
    for part in std::path::absolute(path)?.components() {
        if part == Component::ParentDir {
            out.pop();
        } else {
            out.push(part);
        }
        if let Ok(real) = out.canonicalize() {
            out = real;
        }
    }
    Ok(out)
}

/// Refuse a set of destinations in which one is an input, or another destination: the same
/// path, a symlink to it or a hard link to it. Call it before writing anything. `what` names
/// the outputs in the error.
pub fn check_outputs<'a>(
    what: &'static str,
    inputs: impl IntoIterator<Item = &'a Path>,
    outputs: impl IntoIterator<Item = &'a Path>,
) -> Result<()> {
    let mut paths = inputs.into_iter().map(resolve).collect::<Result<Vec<_>>>()?;
    for path in outputs {
        let resolved = resolve(path)?;
        for prior in &paths {
            if *prior == resolved
                || (prior.is_file() && resolved.is_file() && same_file::is_same_file(prior, &resolved)?)
            {
                return Err(Error::out_of_range(
                    what,
                    format!("give the input and each output a different path: {}", path.display()),
                ));
            }
        }
        paths.push(resolved);
    }
    Ok(())
}
