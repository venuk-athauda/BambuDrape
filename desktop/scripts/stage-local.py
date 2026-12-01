#!/usr/bin/env python3
"""Stage a LOCAL desktop payload for BambuDrape, without the release qualification.

stage-ci.py is the release path: on macOS it requires a published reference bundle
(`reference/qualification.json`) that only the Linux x64 build can produce, then runs
qualify.py/finalize.py against it. That is unavailable for a local build.

This script produces the same desktop/build layout from locally built artifacts and
writes a truthful COMPONENTS.json (real sha256 of the files actually staged). It writes
`artifact-qualification.ready` as {"ready": false} -- an honest statement that this build
carries no audited reference outputs. The server reads that and reports the engine as
"unqualified", which is correct and does not block slicing.

Nothing here asserts a validation that did not run.

Usage:  python3 desktop/scripts/stage-local.py [--arch arm64|x64]
"""
import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]

RESOURCE_DIRS = ['profiles', 'nonplanar', 'info', 'printers', 'filament_mixing',
                 'fonts', 'handy_models', 'calib', 'cert', 'flush']


def digest(path: Path) -> str:
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def write_json(path: Path, value) -> None:
    path.write_text(json.dumps(value, indent=2) + '\n', encoding='utf-8')


def run(*cmd, **kw):
    print('+', ' '.join(str(c) for c in cmd), flush=True)
    subprocess.run([str(c) for c in cmd], check=True, **kw)


def payload_modes(root: Path, executables: set) -> None:
    for item in [root, *root.rglob('*')]:
        if item.is_dir():
            item.chmod(0o755)
        elif item.is_file():
            item.chmod(0o755 if item in executables or item.suffix.lower() in {'.dylib', '.so'} else 0o644)


def resource_identity(root: Path):
    """Identical to stage-ci.resource_identity and the Go server's bundleResourceHash."""
    h = hashlib.sha256()
    count = 0

    def visit(directory: Path):
        nonlocal count
        for path in sorted(directory.iterdir(), key=lambda p: p.name):
            if path.is_symlink():
                raise RuntimeError(f'Resource symlink: {path}')
            if path.is_dir():
                visit(path)
            else:
                h.update(f'{path.relative_to(root).as_posix()}\0{digest(path)}\n'.encode())
                count += 1

    visit(root)
    return h.hexdigest(), count


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument('--arch', choices=['arm64', 'x64'], default='arm64')
    ap.add_argument('--tool', type=Path, default=ROOT / 'build-native/tool/nonplanar_slice_tool')
    args = ap.parse_args()

    if sys.platform != 'darwin':
        raise SystemExit('stage-local.py currently targets macOS only')
    if not args.tool.is_file():
        raise SystemExit(f'engine not built: {args.tool}\nrun .github/scripts/build/engine.sh mac {args.arch}')

    build = ROOT / 'desktop/build'
    build.mkdir(parents=True, exist_ok=True)
    engine = build / f'engine-mac-{args.arch}'
    web = build / 'web'
    for d in (engine, web):
        if d.exists():
            shutil.rmtree(d)
    engine.mkdir()

    # --- web bundle -------------------------------------------------------
    if not (ROOT / 'web/dist').is_dir():
        raise SystemExit('web/dist missing: run  npm ci --prefix web && npm run build --prefix web')
    shutil.copytree(ROOT / 'web/dist', web,
                    ignore=shutil.ignore_patterns('*.map', '*.pdb', '*.d.ts', 'bundle-report.json',
                                                  'bundle-report.json.br', 'bundle-report.json.gz'))
    shutil.copy2(ROOT / 'LICENSE', web / 'licence.txt')

    revision = subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=ROOT, text=True).strip()
    dirty = subprocess.check_output(['git', 'status', '--porcelain'], cwd=ROOT, text=True).strip() != ''
    if dirty:
        print('NOTE: working tree is dirty; COMPONENTS.json records real file hashes, '
              'but *_source refers to the last commit, not the exact working tree.', flush=True)

    # --- engine payload ---------------------------------------------------
    native = engine / 'nonplanar_slice_tool'
    shutil.copy2(args.tool, native)
    native.chmod(0o755)

    resources = engine / 'resources'
    for name in RESOURCE_DIRS:
        src = ROOT / 'engine/resources' / name
        if src.is_dir():
            shutil.copytree(src, resources / name)
    run(native, '--flatten-catalog', resources / 'catalog', '--profiles', ROOT / 'engine/resources/profiles')
    run(sys.executable, ROOT / 'desktop/scripts/compact-profiles.py', resources)

    shutil.copytree(ROOT / 'server/support-fins', engine / 'support-fins')
    shutil.copy2(ROOT / 'server/schemas.json', engine / 'schemas.json')

    # --- server -----------------------------------------------------------
    server = engine / 'orca-webapp-server'
    env = {**os.environ, 'CGO_ENABLED': '0', 'GOTOOLCHAIN': 'local',
           'GOARCH': {'x64': 'amd64', 'arm64': 'arm64'}[args.arch]}
    run('go', 'build', '-trimpath', '-mod=vendor', '-ldflags',
        f'-s -w -X main.buildRevision={revision} -X main.buildImage=bambudrape-desktop-mac-{args.arch}',
        '-o', server, '.', cwd=ROOT / 'server', env=env)
    server.chmod(0o755)
    run('codesign', '--force', '--sign', '-', server)

    # --- manifests --------------------------------------------------------
    resource_hash, count = resource_identity(resources)
    print(f'resources: {count} files, sha256 {resource_hash}')

    # publication_main_sha is an identity field: the commit this payload was built from.
    # desktop/src/main.ts healthy() requires it to equal COMPONENTS.json server_source.
    write_json(engine / 'surface-manifest.json', {
        'source_sha': revision,
        'publication_main_sha': revision,
        'binary_sha256': digest(native),
        'resources_sha256': resource_hash,
        'available': True,
    })
    # Truthful: this build carries no audited reference outputs.
    write_json(engine / 'artifact-qualification.ready', {'ready': False})

    components = {
        'client_source': revision,
        'server_source': revision,
        'native_source': revision,
        'native_binary_sha256': digest(native),
        'native_resources_sha256': resource_hash,
        'server_binary_sha256': digest(server),
        'native_manifest_sha256': digest(engine / 'surface-manifest.json'),
        'native_qualification_sha256': digest(engine / 'artifact-qualification.ready'),
        'support_fins_sha256': digest(engine / 'support-fins/support-fins.mjs'),
    }
    write_json(engine / 'COMPONENTS.json', components)
    write_json(web / 'COMPONENTS.json', components)
    (web / 'REVISION.txt').write_text(revision + '\n', encoding='utf-8')

    payload_modes(engine, {native, server})
    payload_modes(web, set())

    print(f'\nstaged {engine}')
    print(f'staged {web}')
    print('\nnext:  cd desktop && npm start        # dev run')
    print('       cd desktop && npm run dist:mac  # package .app/.dmg')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
