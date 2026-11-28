#!/usr/bin/env bash
# setup.sh: install the EdgeR.jl development toolchain, no root needed (Linux).
#
#   julia   official Julia binary in ~/julia/julia-$JULIA_VERSION,
#           linked as ~/bin/julia (~/bin is added to PATH if missing)
#   r       micromamba env "edger-ref": R 4.6 + compilers, with edgeR and limma
#           built from the pinned Bioconductor 3.24 source tarballs (and
#           limma's dependency statmod from CRAN, which conda-forge did not yet
#           build for R 4.6). The tarballs and their unpacked source stay in
#           vendor/ (git-ignored) so the original code is at hand while porting.
#
# Only test/reference/make_refs.R needs R. The Julia tests read the committed
# reference files, so CI and users need Julia alone.
#
# Usage: ./setup.sh [all|julia|r]    (default: all)
set -euo pipefail

JULIA_VERSION=1.13.4
JULIA_SHA256_x86_64=cf1658f13b91facccd57d41464d7125a0e48a1d24f49062d71532d04d4ec4130
JULIA_SHA256_aarch64=d1814cb51e49a1ecd0c95ff0e4ac267ec5ddaba051f5eed2d866d55e40274de5

R_ENV=edger-ref
R_VERSION=4.6
BIOC_VERSION=3.24
EDGER_VERSION=5.0.0
EDGER_SHA256=ffe30855accea535294b5533be978ec139c067a81f12cec83f8cec3aab30aa92
LIMMA_VERSION=4.0.0
LIMMA_SHA256=812833d1b99f313700d585ba99b5d430a5ef909d80c5e861ae9365cd7a7a7ab4
STATMOD_VERSION=1.5.2
STATMOD_SHA256=5f83d82043c5e26f1048fc0139580da1b7e40becf95fb4cb26ed3afcd46a581d
# for the references of the Salmon reader (catchSalmon reads meta_info.json)
JSONLITE_VERSION=2.0.0
JSONLITE_SHA256=75eb910c82b350ec33f094779da0f87bff154c232e4ae39c9896a9b89f3ac82d
# for the references of goana/kegga's trend correction (Wallenius' distribution)
BIASEDURN_VERSION=2.0.12
BIASEDURN_SHA256=29b3b596431c5364e3be9aae2068adb44a205de31c66ec3fa1ef06a4ab8c5792

BIOC_URL=https://bioconductor.org/packages/$BIOC_VERSION/bioc/src/contrib
CRAN_URL=https://cloud.r-project.org/src/contrib

repo=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
vendor=$repo/vendor
bindir=$HOME/bin

say() { printf '==> %s\n' "$*"; }
die() { printf 'setup.sh: %s\n' "$*" >&2; exit 1; }

[[ $(uname -s) == Linux ]] || die "only Linux is supported (see PLAN.md)"

# download URL DEST SHA256: fetch to DEST.part, verify, then move into place.
# Returns 1 if the fetch fails; a checksum mismatch is fatal.
download() {
    local url=$1 dest=$2 sha=$3
    curl -fsSL --retry 3 -o "$dest.part" "$url" || { rm -f "$dest.part"; return 1; }
    echo "$sha  $dest.part" | sha256sum -c --quiet - \
        || { rm -f "$dest.part"; die "checksum mismatch for $url"; }
    mv "$dest.part" "$dest"
}

ensure_bindir_on_path() {
    mkdir -p "$bindir"
    case ":$PATH:" in *":$bindir:"*) return ;; esac
    local rc marker="# added by edger_julia setup.sh: ~/bin on PATH"
    case ${SHELL##*/} in
        zsh) rc=$HOME/.zshrc ;;
        *)   rc=$HOME/.bashrc ;;
    esac
    if ! grep -qF "$marker" "$rc" 2>/dev/null; then
        # shellcheck disable=SC2016  # $PATH/$HOME must stay literal in the rc file
        printf '\n%s\ncase ":$PATH:" in *":$HOME/bin:"*) ;; *) PATH="$HOME/bin:$PATH" ;; esac\n' \
            "$marker" >> "$rc"
        say "added ~/bin to PATH in $rc (open a new shell to pick it up)"
    fi
}

install_julia() {
    local arch sha dir=$HOME/julia/julia-$JULIA_VERSION
    case $(uname -m) in
        x86_64)        arch=x86_64;  sha=$JULIA_SHA256_x86_64 ;;
        aarch64|arm64) arch=aarch64; sha=$JULIA_SHA256_aarch64 ;;
        *) die "no pinned Julia build for $(uname -m)" ;;
    esac
    if [[ -x $dir/bin/julia ]]; then
        say "Julia $JULIA_VERSION already in $dir"
    else
        say "installing Julia $JULIA_VERSION into $dir"
        local minor=${JULIA_VERSION%.*} sub=$arch tmp
        [[ $arch == x86_64 ]] && sub=x64
        tmp=$(mktemp -d)
        download "https://julialang-s3.julialang.org/bin/linux/$sub/$minor/julia-$JULIA_VERSION-linux-$arch.tar.gz" \
            "$tmp/julia.tar.gz" "$sha"
        mkdir -p "$HOME/julia"
        tar -xzf "$tmp/julia.tar.gz" -C "$HOME/julia"
        rm -rf "$tmp"
    fi
    ensure_bindir_on_path
    ln -sfn "$dir/bin/julia" "$bindir/julia"
    "$bindir/julia" --version
}

# fetch_src BASE_URL NAME VERSION SHA256: R source tarball to vendor/,
# unpacked to vendor/NAME-VERSION/NAME
fetch_src() {
    local base=$1 name=$2 version=$3 sha=$4
    local tarball=$vendor/${name}_$version.tar.gz
    mkdir -p "$vendor"
    if [[ ! -f $tarball ]]; then
        say "downloading $name $version"
        # CRAN and Bioconductor move superseded releases to Archive/
        download "$base/${name}_$version.tar.gz" "$tarball" "$sha" \
            || download "$base/Archive/$name/${name}_$version.tar.gz" "$tarball" "$sha" \
            || die "could not download $name $version"
    fi
    if [[ ! -d $vendor/$name-$version ]]; then
        mkdir "$vendor/$name-$version"
        tar -xzf "$tarball" -C "$vendor/$name-$version"
    fi
}

install_r() {
    command -v micromamba >/dev/null || die "micromamba not found"
    fetch_src "$CRAN_URL" statmod "$STATMOD_VERSION" "$STATMOD_SHA256"
    fetch_src "$CRAN_URL" jsonlite "$JSONLITE_VERSION" "$JSONLITE_SHA256"
    fetch_src "$CRAN_URL" BiasedUrn "$BIASEDURN_VERSION" "$BIASEDURN_SHA256"
    fetch_src "$BIOC_URL" limma "$LIMMA_VERSION" "$LIMMA_SHA256"
    fetch_src "$BIOC_URL" edgeR "$EDGER_VERSION" "$EDGER_SHA256"

    if micromamba env list | awk '{print $1}' | grep -qx "$R_ENV"; then
        say "micromamba env $R_ENV exists"
    else
        say "creating micromamba env $R_ENV (R $R_VERSION)"
        micromamba create -y -n "$R_ENV" -c conda-forge \
            "r-base=$R_VERSION" compilers make
    fi

    local pkg version
    for pkg in statmod:$STATMOD_VERSION jsonlite:$JSONLITE_VERSION BiasedUrn:$BIASEDURN_VERSION limma:$LIMMA_VERSION \
               edgeR:$EDGER_VERSION; do
        version=${pkg#*:} pkg=${pkg%%:*}
        if micromamba run -n "$R_ENV" Rscript -e \
            "quit(status = !requireNamespace('$pkg', quietly = TRUE) || packageVersion('$pkg') != '$version')" \
            >/dev/null 2>&1; then
            say "$pkg $version already installed in $R_ENV"
        else
            say "building $pkg $version in $R_ENV"
            micromamba run -n "$R_ENV" R CMD INSTALL "$vendor/${pkg}_$version.tar.gz"
        fi
    done
    micromamba run -n "$R_ENV" Rscript -e \
        'cat(R.version.string, "| edgeR", format(packageVersion("edgeR")), "| limma", format(packageVersion("limma")), "\n")'
}

case ${1:-all} in
    all)   install_julia; install_r ;;
    julia) install_julia ;;
    r)     install_r ;;
    *)     die "usage: $0 [all|julia|r]" ;;
esac
