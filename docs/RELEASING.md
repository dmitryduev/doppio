# Releasing doppio

The first release is 0.1.0, tagged on 2026-11-30. This page says what a release is, how to cut one
and what was set up once by hand. What was run and what was not is at the end.

## What a release is

One version number, the `version` of `[workspace.package]` in `Cargo.toml`. Every crate inherits it, so
it is what `doppio --version`, `crema --version`, `doppio.__version__`, the wheel and the provenance
of every product say. A release of version X.Y.Z is the tag `vX.Y.Z` and what CI builds from it:

| artifact | for | contents |
|---|---|---|
| wheel `vlbi-X.Y.Z-cp311-abi3-<platform>.whl`, four of them | `pip install vlbi`, `uv pip install vlbi`, `uv tool install vlbi` | the Python package `doppio` (one abi3 extension for Python 3.11 and later), the programs `doppio` and `crema`, the license files |
| sdist `vlbi-X.Y.Z.tar.gz` | platforms without a wheel | sources of the crates the extension needs and their bundled catalogs; no test data; builds the Python package **without** the two programs |
| archive `doppio-X.Y.Z-<target>.tar.gz`, four of them | people without Python | `doppio`, `crema`, the license files |
| `SHA256SUMS` | | checksums of all of the above |

Platforms: Linux x86_64 and aarch64 (built in the `manylinux_2_28` image: glibc 2.28 or later),
macOS arm64 and x86_64. Sizes of the rehearsal of 2026-11-25: a wheel 16.6 to 18.2 MB (the extension
and the two programs each carry the code and the compiled-in catalogs), an archive of the two
programs 9.0 to 10.0 MB, the sdist 1.2 MB. The calibrator catalog, bundled on 2026-11-26, adds
1.2 MB to the extension and to each program (measured on macOS arm64: wheel 20.4 MB, sdist 2.4 MB).

### How one wheel carries the programs

maturin builds either an extension module or binaries, and only those of the crate it is pointed at.
It does copy a wheel data directory into the wheel, and files under `scripts/` of that directory are
what an installer puts on `PATH`. So `tools/build_wheel.sh` compiles `doppio-cli` and `doppio-tui`
first, copies the two binaries to `crates/doppio-py/doppio.data/scripts/` (ignored by git), and then
runs `maturin build`. The binaries in the wheel are the ordinary native programs; Python is not
involved when they run. A second distribution for the programs is not needed.

The wheel and source distribution also carry the typed Python package, including the
NumPy workflows for inverse phase referencing, atmosphere fitting and MultiView.
`tools/smoke_wheel.sh` checks their imports and typing files in a fresh environment.

The limit of this: only `tools/build_wheel.sh` produces the complete wheel. `maturin develop`, `pip
install` from the sdist and `pip install git+...#subdirectory=crates/doppio-py` give the Python
package alone, and say nothing about it. From source the programs come from cargo (below).

## Cutting a release

From a clean `main` on which CI is green, on a branch (nothing is committed to `main` directly):

```
V=0.5.0
sed -i.bak "s/^version = \".*\"/version = \"$V\"/" Cargo.toml && rm Cargo.toml.bak && cargo update --workspace
```

The same pull request moves the version in the prose (`README.md`, `crates/doppio-py/README.md`, this
page, the upgrade note in `GROUNDS.md`) and empties `CHANGELOG.unreleased.md`, whose entries become
the notes of the GitHub release (`gh release edit "v$V" --notes-file ...` once the release exists).
When it is merged and CI on `main` is green, tag the merge commit:

```
git fetch origin && git tag "v$V" origin/main && git push origin "v$V"
```

The `sed` line changes one line of `Cargo.toml`, and `cargo update` the workspace entries of `Cargo.lock`.
A version with a hyphen (`0.4.0-rc.1`) becomes a GitHub pre-release and the PyPI version `0.4.0rc1`.

The first release, 0.1.0, was the version `Cargo.toml` already carried: it was tagged without the
version bump.

Then `.github/workflows/release.yml` runs:

1. `version`: fails unless the tag is `v` + the workspace version.
2. `wheels-linux`, `wheels-macos`: on each of the four platforms `tools/build_wheel.sh`, then
   `tools/smoke_wheel.sh` installs the wheel into a fresh virtual environment and requires that
   `doppio --version` and `crema --version` print the workspace version, that `crema --help` runs, and
   that `import doppio` parses the GR035 schedule; then the two programs are packed into the archive.
3. `sdist`: `maturin sdist`.
4. `github-release`: `SHA256SUMS`, then the GitHub release with all files. Its notes are the subjects
   of the commits since the previous tag (`git log`), so write commit subjects a user can read.
5. `pypi`: uploads wheels and sdist by Trusted Publishing. The `pypi` environment has a required
   reviewer, the owner of the repository: the job waits for a click (Actions > the run > Review
   deployments), which leaves time to look at the GitHub release first. A PyPI upload cannot be
   repeated or replaced. Rehearse before the first tag with `gh workflow run release.yml -f
   testpypi=true`: the `testpypi` job is the `pypi` job step for step against the other site.

`.github/workflows/packaging.yml` runs on pull requests that touch a manifest, `crates/doppio-py`, the
two scripts or `.github`: a dev-profile wheel on Linux x86_64 through the same steps, and the sdist.

## Once, by hand

1. **PyPI and TestPyPI accounts** (two sites, two accounts, two-factor authentication on both).
   Done by the owner.
2. **Trusted publishers.** Added by the owner on 2026-11-30, as pending publishers before the first
   upload. On pypi.org, Account > Publishing > "Add a new pending publisher":

   | field | value |
   |---|---|
   | PyPI project name | `vlbi` |
   | owner | `dmitryduev` |
   | repository name | `doppio` |
   | workflow name | `release.yml` |
   | environment name | `pypi` |

   On test.pypi.org the same with environment `testpypi`. A pending publisher does not reserve the
   name: the name is taken by the first upload, and if somebody else registers it before that, the
   pending publisher is void (PyPI documentation). No token is created or stored.
3. **GitHub environments.** Done on 2026-11-30: `pypi` accepts deployments from tags `v*` only and
   needs the approval of the owner; `testpypi` has no protection. The names are what the trusted
   publishers and `release.yml` refer to. If the repository is ever created anew, they have to be
   created again before the first tag (a tag would otherwise create `pypi` on the fly, with no policy
   and no reviewer):

   ```
   gh api -X PUT repos/dmitryduev/doppio/environments/testpypi
   echo '{"reviewers":[{"type":"User","id":USER_ID}],"deployment_branch_policy":{"protected_branches":false,"custom_branch_policies":true}}' \
     | gh api -X PUT repos/dmitryduev/doppio/environments/pypi --input -
   gh api -X POST repos/dmitryduev/doppio/environments/pypi/deployment-branch-policies -f name='v*' -f type=tag
   ```

   (`gh api user --jq .id` prints the id.) If the repository gets another name or owner, the trusted
   publishers must name it.

## Rehearsing

Locally, the same two scripts CI runs (needs cargo, and maturin on `PATH`):

```
tools/build_wheel.sh && tools/smoke_wheel.sh dist/*.whl
```

On GitHub, without a tag: Actions > release > Run workflow, or `gh workflow run release.yml`. It
builds and checks everything on the four platforms and publishes nothing; it creates no GitHub
release. With `gh workflow run release.yml -f testpypi=true` it also uploads wheels and sdist to
TestPyPI (which needs the pending publisher there). Then

```
pip install -i https://test.pypi.org/simple/ --extra-index-url https://pypi.org/simple/ vlbi
```

TestPyPI keeps a version forever as PyPI does, so a second rehearsal of the same version uploads
nothing (the workflow skips existing files instead of failing). To rehearse an upload again, rehearse
a pre-release version. The artifacts of any run (wheels, archives) can also be downloaded from the
run's page by anybody signed in to GitHub.

## Taking a release back

- **PyPI**: project > Manage > Releases > Options > Yank, with a reason. A yanked version is skipped
  by `pip install vlbi` and still installable by its exact number, which is what a broken
  release needs. Deleting is possible and final: the version number can never be used again. Then fix
  and release the next patch version.
- **GitHub**: `gh release delete vX.Y.Z --cleanup-tag` removes release and tag, or
  `gh release edit vX.Y.Z --prerelease` demotes it.

## Names

Decided by the owner on 2026-11-25: the distribution on PyPI is `vlbi` (free on PyPI and TestPyPI that
day), the repository stays `dmitryduev/doppio`, the import name stays `doppio`, the programs stay
`doppio` and `crema`. So: `uv pip install vlbi`, then `import doppio` and `crema`.

`doppio` (73 releases, the last in 2022) and `crema` (music analysis, 2022) are taken on PyPI by
unrelated projects. In one environment `vlbi` cannot live with them if they install a module `doppio`
or a program `crema` (not checked what they install); `uv tool install` and `pipx` isolate it.

The name is not reserved until the first upload. It is set in one place, `name` in
`crates/doppio-py/pyproject.toml`; besides that line it appears in the pending publishers on PyPI and
TestPyPI and in the prose that tells people what to type (`README.md`, `crates/doppio-py/README.md`,
this page). Nothing in the workflows or scripts names it, except the link to the PyPI project in
`release.yml`. An environment that still has a distribution `doppio` or `doppio-vlbi` from an earlier
`maturin develop` needs `uv pip uninstall doppio doppio-vlbi` once, or it lists both.

**crates.io.** `doppio` and `doppio-cli` belong to an active, unrelated project there, `crema` is
taken; `doppio-core`, `doppio-tui`, `doppio-py`, `crema-tui` are free.

Recommendation: do not publish there, and that is how the workspace is set (`publish = false` in
`[workspace.package]`, inherited by every crate, so `cargo publish` refuses). The crates are one
application cut into parts, with no API anybody was promised. Publishing would mean: a new name for
the pipeline crate and the command-line crate, hence a different name on crates.io than everywhere
else; fourteen crates to publish in dependency order at every release; an `include` list per crate to
keep test data out of the 10 MB limit; and versions that can be yanked but never removed. Who wants
the programs without Python has the archives, or cargo:

```
cargo install --locked --git https://github.com/dmitryduev/doppio doppio-cli doppio-tui
cargo install --locked --git https://github.com/dmitryduev/doppio --tag v0.5.0 doppio-cli doppio-tui
```

Both put `doppio` and `crema` into `~/.cargo/bin`. If a Rust user asks for the library, publish then,
under another name for the pipeline crate, and switch the flag per crate.

## Platforms that are not built

- **Windows.** The workspace has never been compiled or run there: it was developed on macOS, CI runs
  on Linux. Nothing in the sources is known to be Unix-only (no `std::os::unix` outside one test),
  but that is a reading, not a build. The packaging adds two obstacles of its own: the build and check
  scripts are POSIX shell, and the license files in `crates/doppio-py` are symbolic links. To find
  out, add a `windows-latest` job that runs `cargo build --workspace` and see what breaks.
- **Linux with musl** (Alpine) and glibc older than 2.28: no wheel; pip falls back to the sdist.

## What was run, and what was not

Run on macOS arm64 on 2026-11-24:

- `tools/build_wheel.sh` (release profile, and `PROFILE=dev`) and `tools/smoke_wheel.sh` on its wheels.
- `CARGO_BUILD_TARGET=x86_64-apple-darwin tools/build_wheel.sh`: a wheel tagged `macosx_10_12_x86_64`
  (16.5 MB); its `doppio --version` runs under Rosetta. The wheel was not installed.
- The arm64 wheel installed with `uv tool install` into a scratch directory: `doppio delay` and
  `crema --snapshot` on GR035 from the installed programs with the repository's data store.
- The arm64 wheel installed into a fresh virtual environment: the 25 tests of `crates/doppio-py/tests`
  pass against it with the data store.
- `maturin sdist`, and a wheel built from the unpacked sdist (the Python package alone, as said
  above). The sdist cannot be built with `--locked`: maturin drops the two program crates from its
  workspace, which leaves `Cargo.lock` with entries cargo wants to remove. pip does not pass `--locked`.
- The version bump of "Cutting a release" on a copy of the manifests; the release-notes commands of
  the `github-release` job in a scratch repository with two tags; the archive step of the wheel action.
- `cargo install --locked --git <this repository as a file URL> doppio-cli doppio-tui`, and the two
  `cargo install --path` commands of [GROUNDS.md](GROUNDS.md) ("Building from source").
- The workflow files parse as YAML; job dependencies, matrix keys and the inputs of the local action
  were checked by a script.

Run on GitHub on 2026-11-25, in the private repository this one was published from (12 minutes): the
`release` workflow as a manual run that publishes nothing. On all four platforms the
wheel was built (Linux in the `manylinux_2_28` image), installed into a fresh environment and checked
by `tools/smoke_wheel.sh`, which now also unpacks the bundled grid from the installed program with an
empty store and no network; the sdist was built. Sizes are at the top of this page. The first attempt
failed before any build: the action `astral-sh/setup-uv` has no `v10` tag, only full versions, and is
pinned to `v10.4.0` since. An independent review then took the artifacts of a run apart: platform
tags, the glibc and library needs of the Linux programs (2.28, nothing unusual), the metadata,
`twine check --strict` on wheels and sdist, a wheel built from the sdist as pip builds it, and the
tag path read job by job with the release-notes step simulated. `ci.yml` and `packaging.yml` ran on
a pull request there.

Run on GitHub on 2026-11-30, in this repository (`gh workflow run release.yml -f testpypi=true`, 21
minutes): the four wheels and the sdist were built, checked and uploaded to TestPyPI by Trusted
Publishing, the first run of a job with an environment and of the publish action. Then `vlbi` 0.1.0
was installed from TestPyPI into a fresh virtual environment on macOS arm64: `doppio --version`,
`crema --version`, `doppio museum`, the bundled grid unpacked with no network, `import doppio` and
the GR035 schedule read. That upload was built before `doppio data update` was merged, so the files
on TestPyPI are not those of the release.

The tag `v0.1.0` then ran the path of a tag for the first time, on 2026-11-30: the GitHub release with
its ten files, the approval of the `pypi` environment by the owner, the upload by Trusted Publishing.
The wheel of that release was installed from PyPI with uv on macOS arm64 the same day.

Not run: actionlint (not installed here).
