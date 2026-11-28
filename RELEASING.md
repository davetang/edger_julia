# Releasing EdgeR.jl

Releases are registered in Julia's
[General registry](https://github.com/JuliaRegistries/General), after which
anyone can install the package with `] add EdgeR`.

## Once, before the first release

1. **Rename the GitHub repository to `EdgeR.jl`** (Settings, Repository
   name). The registry's automatic checks require the repository URL to
   end in `/EdgeR.jl.git`. GitHub redirects the old URL; update the local
   remote with
   `git remote set-url origin git@github.com:davetang/EdgeR.jl.git`, and
   the URLs in `README.md` and `vignettes/edgeR-users.md`.
2. **Make the repository public** (Settings, Danger zone): the registry
   downloads the code from it.
3. **Install the [JuliaRegistrator](https://github.com/apps/julia-registrator)
   GitHub app** on the repository.

The name `EdgeR` meets the registry's naming rules (checked against the
14,869 registered packages on 28 Nov 2026: no name within the edit
distances the checks use), the licence is OSI-approved (GPL-2.0-or-later,
`LICENSE`), and every dependency and `julia` has an upper-bounded
`[compat]` entry.

## Each release

1. Make sure CI passes on `main`.
2. Set `version` in `Project.toml` (no `-DEV` suffix) and describe the
   release in `NEWS.md`. Versions follow semantic versioning: before 1.0,
   a breaking change bumps the minor version (0.1.x to 0.2.0).
3. On GitHub, comment on the commit to release (or on an issue):

   ```
   @JuliaRegistrator register

   Release notes:

   <the NEWS.md entry>
   ```

4. Registrator opens a pull request in General. Its automatic checks run;
   a new package also waits a few days before it is merged.
5. After the merge, TagBot (`.github/workflows/TagBot.yml`) creates the git
   tag (`v0.1.0`) and the GitHub release.

CompatHelper (`.github/workflows/CompatHelper.yml`) opens pull requests
when dependencies release new major versions.
