# Releasing EdgeR.jl

EdgeR.jl is not registered in Julia's General registry: it is installed
from GitHub,

```julia
] add https://github.com/davetang/edger_julia           # the latest commit on main
] add https://github.com/davetang/edger_julia#v0.1.0    # a release
```

A release is a git tag on `main`.

## Each release

1. Make sure CI passes on `main`.
2. Set `version` in `Project.toml` (no `-DEV` suffix) and describe the
   release in `NEWS.md`. Versions follow semantic versioning: before 1.0,
   a breaking change bumps the minor version (0.1.x to 0.2.0). Commit.
3. Tag the commit and push the tag:

   ```sh
   git tag -a v0.1.0 -m "EdgeR.jl v0.1.0"
   git push origin v0.1.0
   ```

4. Optionally, make a GitHub release from the tag with the `NEWS.md` entry
   (`gh release create v0.1.0 --notes-file <file>`).
5. Set `version` to the next one with `-DEV` (`0.1.1-DEV`), so that
   development versions are never mistaken for the release.

CompatHelper (`.github/workflows/CompatHelper.yml`) opens pull requests
when dependencies release new major versions.

## Registering later

To make `] add EdgeR` work, register the package in General: rename the
repository to `EdgeR.jl` (the registry's automatic checks require a URL
ending in `/EdgeR.jl.git`; GitHub redirects the old one), make it public,
install the [JuliaRegistrator](https://github.com/apps/julia-registrator)
app and comment `@JuliaRegistrator register` on the release commit. The
name `EdgeR` passes the registry's naming checks (checked 28 Nov 2026), the
licence is OSI-approved and every dependency has an upper-bounded
`[compat]` entry. [TagBot](https://github.com/JuliaRegistries/TagBot) then
tags registered versions.
