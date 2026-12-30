#!/usr/bin/env bash
# Build the combined public site (landing page, book, range calculator,
# simulator, gallery, validation, API docs) into site/dist, and optionally
# publish it to Cloudflare Pages.
#
#   scripts/deploy-site.sh --no-deploy     build only (what CI runs on a PR)
#   scripts/deploy-site.sh                 build, then publish
#   scripts/deploy-site.sh --publish-only  publish an existing site/dist
#
# The build is the one .github/workflows/book.yml uses for GitHub Pages, so
# the two hosts serve the same tree and published URLs stay valid.
#
# Needs: a stable Rust toolchain with the wasm32-unknown-unknown target,
# wasm-bindgen at the version pinned in lindhard-wasm/Cargo.toml, mdbook, and
# python3. Publishing also needs node (npx) for the Cloudflare Pages CLI.
#
# Publishing credentials come from the environment (CLOUDFLARE_API_TOKEN and
# CLOUDFLARE_ACCOUNT_ID). If they are unset, the script sources an owner-only
# env file named by LINDHARD_CF_ENV_FILE (default ~/.cloudflare/lindhard.env),
# kept outside the repository. The Pages project name is LINDHARD_PAGES_PROJECT
# (default "lindhard"). Missing credentials are an error for a publish.
set -euo pipefail

here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
root="$(dirname "$here")"
dist="$root/site/dist"
mode=all

for arg in "$@"; do
  case "$arg" in
    --no-deploy) mode=build ;;
    --publish-only) mode=publish ;;
    -h|--help) sed -n '2,22p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'; exit 0 ;;
    *) echo "unknown argument: $arg" >&2; exit 2 ;;
  esac
done

build() {
  cd "$root"
  local web=lindhard-wasm/web calc=book/src/calculator
  "$web/../build.sh" web "$calc/pkg"
  # What the calculator ships is declared here once: these lists drive the
  # copies below and the service worker's offline cache. A new file the page
  # fetches is added here and nowhere else.
  local web_files=(simulator.html simulator.js worker.js toml_model.js run_view.js plots.js
    file_run.js file_view.js)
  # The presets of the electron and dynamic runs: the repository's examples.
  local presets=(examples/electron/e_10keV_si.toml examples/electron/e_10keV_resist_on_si.toml
    examples/electron/synthetic_plasmon_elf.toml examples/dynamic/as_1keV_si_film.toml)
  # Served paths under calculator/: the copies, the Quick range entry generated
  # below, the stylesheets assemble_site.py adds and wasm-bindgen's outputs.
  local assets=(index.html "${web_files[@]}" "${presets[@]##*/}" tokens.css chrome.css
    pkg/lindhard_wasm.js pkg/lindhard_wasm_bg.wasm)
  cp "${web_files[@]/#/$web/}" "${presets[@]}" "$calc/"
  # calculator/index.html is the simulator page in its Quick range state: the
  # same file with data-view="quick" on the body (read by simulator.js) and the
  # range calculator's title. One page, so one plot and one set of defaults.
  sed -e 's|^<body>$|<body data-view="quick">|' \
      -e 's|<title>lindhard simulator</title>|<title>lindhard range calculator</title>|' \
      "$web/simulator.html" > "$calc/index.html"
  grep -q '^<body data-view="quick">$' "$calc/index.html" || { echo "error: Quick range entry was not generated" >&2; exit 1; }
  mdbook build book
  cargo doc -p lindhard --no-deps
  local target_dir
  target_dir="$(cargo metadata --format-version 1 --no-deps |
    python3 -c 'import json,sys; print(json.load(sys.stdin)["target_directory"])')"
  mkdir -p book/book/api
  cp -r "$target_dir/doc/." book/book/api/
  rm -rf book/book/game
  mkdir -p book/book/game
  cp -r site/game/. book/book/game/
  if [ -f site/_headers ]; then
    cp site/_headers book/book/_headers
  fi
  # Stamp a content hash onto unhashed game JS/CSS/WASM imports so browsers do
  # not pair a fresh max-age=0 game/index.html with a cached app.js or wasm glue.
  python3 - <<'PY'
import hashlib
import posixpath
from pathlib import Path

root = Path("book/book")
ASSETS = {
    "game/index.html": ("./style.css", "./app.js"),
    "game/app.js": (
        "../calculator/pkg/lindhard_wasm.js",
        "../calculator/pkg/lindhard_wasm_bg.wasm",
        "./audio.js",
        "./scorecard.js",
    ),
}


def staged(referrer: str, url: str) -> Path:
    return root / posixpath.normpath(posixpath.join(posixpath.dirname(referrer), url))


def read(path: Path) -> bytes:
    try:
        return path.read_bytes()
    except OSError as e:
        raise SystemExit(f"error: cannot read {path}: {e.strerror}") from e


files = {}
for referrer, urls in ASSETS.items():
    for path in (root / referrer, *(staged(referrer, url) for url in urls)):
        if path not in files:
            files[path] = read(path)
vid = hashlib.sha256(b"".join(files.values())).hexdigest()[:16]

for referrer, urls in ASSETS.items():
    text = files[root / referrer].decode("utf-8")
    for url in urls:
        if f'"{url}"' not in text:
            raise SystemExit(f"error: expected {url} in {referrer}")
        text = text.replace(f'"{url}"', f'"{url}?v={vid}"')
    (root / referrer).write_bytes(text.encode("utf-8"))
PY
  python3 validation/assemble_site.py book/book
  # Service worker (offline cache), written from its template once the
  # calculator tree is finished: it precaches the assets, and its cache name
  # carries a hash of them (header and footer included, as assembled into the
  # pages), so a changed deploy replaces the old cache. Files left in the
  # staging directory by an earlier build are in neither.
  python3 - "$web/sw.js" book/book/calculator "${assets[@]}" <<'PY'
import hashlib
import json
import sys
from pathlib import Path

template, calc, *assets = sys.argv[1:]
digest = hashlib.sha256()
for name in assets:
    try:
        data = (Path(calc) / name).read_bytes()
    except OSError as e:
        raise SystemExit(f"error: cannot read calculator asset {name}: {e.strerror}") from e
    digest.update(f"{name}\0{len(data)}\0".encode())
    digest.update(data)

text = Path(template).read_text(encoding="utf-8")
for marker, value in (("__BUILD_ID__", digest.hexdigest()[:16]), ("__ASSETS__", json.dumps(assets))):
    if text.count(marker) != 1:
        raise SystemExit(f"error: expected one {marker} in {template}")
    text = text.replace(marker, value)
(Path(calc) / "sw.js").write_text(text, encoding="utf-8")
PY
  python3 validation/check_site_links.py book/book
  rm -rf "$dist"
  mkdir -p "$dist"
  cp -r book/book/. "$dist/"
  echo "site built in $dist"
}

publish() {
  [ -f "$dist/index.html" ] || { echo "error: $dist has no index.html; build first" >&2; exit 1; }
  if [ -z "${CLOUDFLARE_API_TOKEN:-}" ]; then
    local env_file="${LINDHARD_CF_ENV_FILE:-$HOME/.cloudflare/lindhard.env}"
    [ -f "$env_file" ] || { echo "error: no CLOUDFLARE_API_TOKEN and no env file $env_file" >&2; exit 1; }
    set -a; . "$env_file"; set +a
  fi
  : "${CLOUDFLARE_API_TOKEN:?not set}" "${CLOUDFLARE_ACCOUNT_ID:?not set}"
  cd "$root"
  npx --yes wrangler@4 pages deploy "$dist" \
    --project-name "${LINDHARD_PAGES_PROJECT:-lindhard}" --branch main
}

case "$mode" in
  build) build ;;
  publish) publish ;;
  all) build; publish ;;
esac
