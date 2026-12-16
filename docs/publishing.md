# Publishing to crates.io

Set up the `crates-io` environment in GitHub and add a trusted publisher to
the existing `kira-qc` crate using these settings.

| Setting | Value |
|---|---|
| Repository owner | `ARyaskov` |
| Repository | `kira-qc` |
| Workflow filename | `publish.yml` |
| Environment | `crates-io` |

The environment must permit the intended release tags. Maintainers can use
GitHub tag protection to restrict who can create release tags. The publish job
exchanges a GitHub OIDC identity for a short-lived registry token in that
environment. See the [crates.io Trusted Publishing guide](https://crates.io/docs/trusted-publishing).

Update the package version and lockfile before creating a matching version tag.
Either a pushed tag or a published GitHub Release starts the workflow.
The accepted tag forms are `v1.2.3` and `1.2.3`, with optional semantic
version prerelease identifiers. The tag version must match `Cargo.toml`.

The workflow verifies the event commit through the reusable CI workflow.
Verification includes Rust tests across Linux, macOS and Windows, feature
combinations, formatting, Clippy, the declared minimum Rust version, the
FastQC 0.12.1 comparison and MultiQC 1.33 and 1.35 imports, RustSec dependency checks and a
verified Cargo package. The compatibility oracles retain the Python 3.12
and Temurin 21 versions used by the compatibility workflow.

Only the publication job receives permission to request an OIDC token. It
combines the tag and Release paths using a per-version concurrency group,
with a second registry check inside that group. If a version already exists,
the workflow checks its archive checksum and Git revision. The same revision
is a successful no-op. A different or unverifiable revision requires a
different crate version and investigation of the release state.

After publishing, the workflow waits for the registry index and checks the
published archive checksum and source revision before releasing the lock.

The RustSec workflow also checks the default branch on a weekly schedule and
can be run manually.
