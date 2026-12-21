# Contributing to doppio

Reports, corrections and patches are welcome. doppio computes numbers that end up in correlators
and papers, so the bar for a change is that somebody else can check it.

## Build and test

Rust 1.92 or newer; Python 3.11 or newer for the bindings.

```
cargo fmt --all --check
cargo clippy --workspace --all-targets -- -D warnings
cargo test --workspace
tools/scrub_personal_data.py --check
```

These four are what CI runs, and after them the Python tests that need no data (the last steps of
`.github/workflows/ci.yml`). Tests that need external data print SKIP without a data store; with one
(`doppio data fetch core`, then `DOPPIO_DATA=... DOPPIO_OFFLINE=1 cargo test --workspace`) they run.
Some documents and the generators under `tools/oracle/` name paths under `.notes/` and `.reference/`.
These are the author's working directories and are not in the repository: `.reference/pypride` is a
clone of [pypride](https://github.com/dmitryduev/pypride), `.notes/downloads` holds the upstream files
the generators read (each script names its sources), and the other `.notes` paths are scratch scripts
and logs of the checks that the documents describe. The fixtures the generators wrote are committed, so
the tests need none of this.

The Python tests and the way to build the package are in [docs/PYTHON.md](docs/PYTHON.md), the layout
of the crates in [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md), packaging in
[docs/RELEASING.md](docs/RELEASING.md).

## What a change needs

- **A check that fails without it.** For a model term that means an oracle from an independent
  implementation (ERFA, SPICE, an IERS test case, Calc) or real data, not doppio's own output saved
  as the expected value. [docs/VERIFICATION.md](docs/VERIFICATION.md) shows the standard.
- **The old behavior, if pypride had it.** Where doppio corrects pypride, the defect stays available
  behind a switch (`crates/doppio/src/legacy.rs`), so that old results can be re-derived.
- **Small code.** The standard library before a new dependency, no abstraction for a case that does not
  exist yet. A deliberate shortcut is marked `// ponytail: <its limit, and what to do when it is reached>`.
- **Honest text.** Documentation states what was run and what was not; numbers in it come from a run.

## Third-party files

Every file that comes from somewhere else gets a row in [REFERENCES.md](REFERENCES.md): where it came from,
under which terms, where it sits. Cut fixtures down to what the test reads.

Read a new fixture before adding it: e-mail addresses, telephone numbers, messaging accounts and names
of people in an operational role (principal investigators, contacts, analysts) are masked with `x`,
character for character, so that fixed-width tables keep their layout:

```
tools/scrub_personal_data.py                    # dry run: every occurrence and its replacement
tools/scrub_personal_data.py --apply            # rewrite the files
tools/scrub_personal_data.py --names FILE       # also the names listed in FILE, in fixtures
tools/scrub_personal_data.py --check            # what CI runs: fails on a new occurrence
```

The tool also looks inside `.gz` and `.Z` files; what it finds there is masked by hand and compressed
again. Names are not a pattern: the tool finds them only from a list, which is not in the repository.
Authors credited for a paper, a model, a program or a catalog are attribution and stay.

## Reporting a problem

Say what you ran (the complete command or script), `doppio --version`, the platform, and what you
expected. For a wrong number, attach the product with its provenance (the Parquet file, or the
`.provenance.json` beside SFXC tables): it names every input file and its checksum.

<a id="licence-of-contributions"></a>
## License of contributions

doppio is MIT. A contribution is offered under the same license, without further terms.
