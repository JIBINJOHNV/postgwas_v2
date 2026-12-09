"""Behavioral regressions for incremental, verified installer updates."""
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys
import venv
import zipfile

import pytest

ROOT = Path(__file__).resolve().parents[1]
SETUP = ROOT / "tools/setup"


def run(script, *args, python=sys.executable, env=None):
    return subprocess.run([str(python), "-I", str(SETUP / script), *map(str, args)],
                          env=env, capture_output=True, text=True)


@pytest.fixture
def native(tmp_path):
    source = tmp_path / "checkout"
    recipe = source / "tools/setup/recipes/demo.sh"
    recipe.parent.mkdir(parents=True)
    recipe.write_text("build_demo() { printf demo; }\n")
    prefix = tmp_path / "environment"
    (prefix / "bin").mkdir(parents=True)
    output = prefix / "bin/demo"
    output.write_text("verified executable")
    args = ["--prefix", prefix, "--staging", tmp_path / "staging", "--component", "demo",
            "--source-root", source, "--input", recipe, "--output", output, "--value", "v1"]
    return source, prefix, recipe, output, args


def test_record_survives_failure_before_overall_commit(native):
    source, prefix, recipe, output, args = native
    assert run("installation_state.py", "record", *args).returncode == 0
    assert not (prefix / "share/postgwas/install-state/demo.json").exists()
    assert run("installation_state.py", "check", *args).returncode == 0
    output.write_text("tampered")
    assert run("installation_state.py", "check", *args).returncode == 1


def test_native_record_is_independent_of_checkout_location(native, tmp_path):
    source, prefix, recipe, output, args = native
    assert run("installation_state.py", "record", *args).returncode == 0
    assert run("installation_state.py", "commit", "--prefix", prefix, "--staging", tmp_path / "staging").returncode == 0
    moved = tmp_path / "different checkout"
    copied = moved / recipe.relative_to(source)
    copied.parent.mkdir(parents=True)
    copied.write_bytes(recipe.read_bytes())
    adjusted = [str(x).replace(str(source), str(moved)) for x in args]
    assert run("installation_state.py", "check", *adjusted).returncode == 0
    copied.write_text("different compiler flags")
    assert run("installation_state.py", "check", *adjusted).returncode == 1


def test_download_cache_reuses_verified_bytes_and_recovers_corruption(tmp_path):
    count = tmp_path / "requests"
    fetch = tmp_path / "fetch.py"
    fetch.write_text("import pathlib,sys\np=pathlib.Path(sys.argv[1]);p.write_text(p.read_text()+'x' if p.exists() else 'x')\npathlib.Path(sys.argv[-1]).write_bytes(b'known bytes')\n")
    digest = hashlib.sha256(b"known bytes").hexdigest()
    cache, output = tmp_path / "cache", tmp_path / "output"
    args = ["--cache-directory", cache, "--sha256", digest, "--output", output,
            "--", sys.executable, fetch, count]
    for expected in ["x", "x"]:
        result = run("download_cache.py", *args)
        assert result.returncode == 0, result.stderr
        assert count.read_text() == expected
        assert output.read_bytes() == b"known bytes"
    (cache / digest).write_bytes(b"corrupt")
    assert run("download_cache.py", *args).returncode == 0
    assert count.read_text() == "xx"
    assert output.read_bytes() == b"known bytes"


def test_cache_never_publishes_failed_or_wrong_download(tmp_path):
    digest = hashlib.sha256(b"expected").hexdigest()
    cache, output = tmp_path / "cache", tmp_path / "output"
    result = run("download_cache.py", "--cache-directory", cache, "--sha256", digest,
                 "--output", output, "--", sys.executable, "-c", "import sys;open(sys.argv[-1],'wb').write(b'wrong')")
    assert result.returncode != 0
    assert "SHA-256 mismatch" in result.stderr
    assert not (cache / digest).exists()
    assert not output.exists()


def test_code_only_updates_install_once_and_notice_same_version_changes(tmp_path):
    prefix = tmp_path / "python"
    venv.EnvBuilder(system_site_packages=True, with_pip=False).create(prefix)
    python = prefix / "bin/python"
    source = tmp_path / "project"
    package = source / "src/postgwas"
    package.mkdir(parents=True)
    (source / "pyproject.toml").write_text('''[build-system]
requires=["setuptools", "wheel"]
build-backend="setuptools.build_meta"
[project]
name="postgwas"
version="1.0.0"
license={file="LICENSE"}
[project.optional-dependencies]
analysis=["scdrs @ git+https://github.com/example/tool.git@0123456789012345678901234567890123456789"]
[tool.setuptools.packages.find]
where=["src"]
''')
    code = package / "__init__.py"
    license_text = "Example project license\n"
    (source / "LICENSE").write_text(license_text)
    code.write_text("value = 1\n")
    obsolete = package / "obsolete.py"
    obsolete.write_text("# Removed by the next update\n")
    args = ["package", "--repository-root", source, "--wheel-directory", tmp_path / "wheels"]
    first = run("python_runtime.py", *args, python=python)
    assert first.returncode == 0, first.stdout + first.stderr
    second = run("python_runtime.py", *args, python=python)
    assert second.returncode == 0, second.stdout + second.stderr
    assert "Reusing installed PostGWAS" in second.stdout
    assert "Building wheel" not in second.stdout
    other_prefix = tmp_path / "other-python"
    venv.EnvBuilder(system_site_packages=True, with_pip=False).create(other_prefix)
    shared = run("python_runtime.py", *args, python=other_prefix / "bin/python")
    assert shared.returncode == 0, shared.stdout + shared.stderr
    assert "Building wheel" not in shared.stdout
    assert len(list((tmp_path / "wheels").glob("*/*.whl"))) == 1
    code.write_text("value = 2\n")
    obsolete.unlink()
    stale_build_file = source / "build/lib/postgwas/obsolete.py"
    stale_build_file.parent.mkdir(parents=True, exist_ok=True)
    stale_build_file.write_text("# Left over from the previous wheel build\n")

    spec = importlib.util.spec_from_file_location("package_runtime", SETUP / "python_runtime.py")
    runtime = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(runtime)
    _, sources = runtime.project_sources(source)
    cache_key = hashlib.sha256(json.dumps(sources, sort_keys=True).encode()).hexdigest()
    previous_wheel, = (tmp_path / "wheels").glob("*/*.whl")
    assert "LICENSE" in sources
    with zipfile.ZipFile(previous_wheel) as archive:
        license_path, = (name for name in archive.namelist() if name.endswith("/LICENSE"))
        assert archive.read(license_path).decode() == license_text
    cached_wheel = tmp_path / "wheels" / cache_key / previous_wheel.name
    cached_wheel.parent.mkdir()
    wheel_bytes = previous_wheel.read_bytes()
    cached_wheel.write_bytes(wheel_bytes)
    cached_wheel.with_suffix(".whl.sha256").write_text(hashlib.sha256(wheel_bytes).hexdigest())

    changed = run("python_runtime.py", *args, python=python)
    assert changed.returncode == 0, changed.stdout + changed.stderr
    check = subprocess.run([str(python), "-I", "-c", "import postgwas;print(postgwas.value)"], capture_output=True, text=True)
    assert check.stdout.strip() == "2"
    installed = prefix / ("lib/python%d.%d/site-packages/postgwas/__init__.py" % sys.version_info[:2])
    assert not installed.with_name("obsolete.py").exists()
    assert stale_build_file.is_file()
    installed.unlink()
    repaired = run("python_runtime.py", *args, python=python)
    assert repaired.returncode == 0, repaired.stdout + repaired.stderr
    assert installed.is_file()
    receipt = prefix / "share/postgwas/install-state/python-package.json"
    receipt.write_text("[]")
    recovered = run("python_runtime.py", *args, python=python)
    assert recovered.returncode == 0, recovered.stdout + recovered.stderr
    assert "sources" in json.loads(receipt.read_text())


@pytest.fixture
def catalog_native(native):
    source, prefix, recipe, output, args = native
    setup = source / "tools/setup"
    legacy = setup / "install_external_tools.sh"
    legacy.write_text("# legacy installer with equivalent native build\n")
    (setup / "environment_manager.sh").write_text("# environment management\n")
    catalog = {"demo": {"recipe": "recipes/demo.sh", "legacy_script": legacy.name,
        "legacy_script_sha256": hashlib.sha256(legacy.read_bytes()).hexdigest(),
        "legacy_recipe_sha256": hashlib.sha256(recipe.read_bytes()).hexdigest(),
        "main_dependencies": {"all": ["libfoo"]}}}
    (setup / "component_recipes.json").write_text(json.dumps(catalog))
    meta = prefix / "conda-meta"
    meta.mkdir()
    for name, dependencies in [("libfoo", ["libbar >=1"]), ("libbar", []), ("unrelated", [])]:
        (meta / (name + "-1.0-h0.json")).write_text(json.dumps({"name":name,"version":"1.0","build":"h0","depends":dependencies,"link":{"source":"old temporary cache"}}))
    args += ["--input", str(meta / "*.json"), "--input", str(legacy)]
    return source, prefix, recipe, output, args


def test_shared_helper_and_unrelated_metadata_do_not_rebuild_native(catalog_native):
    source, prefix, recipe, output, args = catalog_native
    assert run("installation_state.py", "record", *args).returncode == 0
    (source / "tools/setup/environment_manager.sh").write_text("# fixed update argument parsing")
    (source / "tools/setup/install_external_tools.sh").write_text("# changed orchestration, unchanged native recipe")
    path = prefix / "conda-meta/unrelated-1.0-h0.json"
    record = json.loads(path.read_text());record["version"] = "2.0";path.write_text(json.dumps(record))
    path = prefix / "conda-meta/libfoo-1.0-h0.json"
    record = json.loads(path.read_text());record["link"]["source"] = "new extraction cache";path.write_text(json.dumps(record))
    assert run("installation_state.py", "check", *args).returncode == 0
    path = prefix / "conda-meta/libbar-1.0-h0.json"
    record = json.loads(path.read_text());record["version"] = "2.0";path.write_text(json.dumps(record))
    assert run("installation_state.py", "check", *args).returncode == 1


@pytest.mark.parametrize("changed", [None,"unapproved-recipe","binary","dependency"])
def test_legacy_migration_requires_known_recipe_and_unchanged_artifacts(catalog_native, changed):
    import importlib.util
    import platform
    source, prefix, recipe, output, args = catalog_native
    spec = importlib.util.spec_from_file_location("migration_state", SETUP / "installation_state.py")
    module = importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    inputs = [str(source / "tools/setup/install_external_tools.sh"),str(source / "tools/setup/environment_manager.sh"),str(prefix / "conda-meta/*.json")]
    previous = {"format":1,"prefix":str(prefix.resolve()),"platform":[platform.system(),platform.machine()],
        "values":["v1"],"input_paths":inputs,"output_paths":[str(output)],
        "inputs":module.snapshot(inputs),"outputs":module.snapshot([str(output)])}
    receipts = prefix / "share/postgwas/install-state"
    receipts.mkdir(parents=True)
    (receipts / "demo.json").write_text(json.dumps(previous))
    if changed == "unapproved-recipe": recipe.write_text("different build settings")
    if changed == "binary": output.write_text("changed")
    if changed == "dependency":
        path = prefix / "conda-meta/libbar-1.0-h0.json"
        record = json.loads(path.read_text());record["version"]="2";path.write_text(json.dumps(record))
    result = run("installation_state.py", "check", *args)
    assert result.returncode == (0 if changed is None else 1), result.stdout + result.stderr
    if changed is None:
        assert run("installation_state.py", "commit", "--prefix", prefix, "--staging", args[3]).returncode == 0
        assert json.loads((receipts / "demo.json").read_text())["format"] == 2


def test_explicit_rebuild_option_bypasses_valid_component_receipt(tmp_path):
    prefix = tmp_path / "prefix"
    (prefix / "bin").mkdir(parents=True)
    (prefix / "bin/python").symlink_to(sys.executable)
    recipe = tmp_path / "recipe"
    recipe.write_text("source version")
    calls = tmp_path / "calls"
    output = prefix / "tool"
    script = '''set -euo pipefail
source "$1/environment_manager.sh"
build() { printf x >> "$CALLS"; printf tool > "$OUTPUT"; }
postgwas_component demo --input "$RECIPE" --output "$OUTPUT" -- build
'''
    environment = dict(os.environ,CONDA_PREFIX=str(prefix),POSTGWAS_SETUP_DIRECTORY=str(SETUP),
        POSTGWAS_INSTALL_STATE_STAGE=str(tmp_path / "staging"),POSTGWAS_INSTALL_UPDATE="true",
        CALLS=str(calls),OUTPUT=str(output),RECIPE=str(recipe))
    for force,want in [("false","x"),("false","x"),("true","xx")]:
        result = subprocess.run(["bash","-c",script,"bash",str(SETUP)],env=dict(environment,POSTGWAS_REBUILD_TOOLS=force),capture_output=True,text=True)
        assert result.returncode == 0, result.stdout + result.stderr
        assert calls.read_text() == want


@pytest.mark.parametrize("requirement,packages,want", [
    ("demo>=2",{"demo":{"version":"2.1"}},True),
    ("demo>=2",{"demo":{"version":"1.0"}},False),
    ("demo",{"demo":{"version":"2","requires":["missing>=1; extra == 'fast'"]}},True),
    ("demo[fast]",{"demo":{"version":"2","requires":["missing>=1; extra == 'fast'"]}},False),
    ("demo @ git+https://example.org/repo.git@abc",{"demo":{"version":"2","direct_url":{"url":"https://example.org/repo.git","vcs_info":{"commit_id":"abc"}}}},True),
    ("demo @ git+https://example.org/repo.git@abc",{"demo":{"version":"2","direct_url":{"url":"https://example.org/repo.git","vcs_info":{"commit_id":"other"}}}},False),
])
def test_requirement_validation_checks_versions_extras_and_source_commits(requirement, packages, want):
    import importlib.util
    spec=importlib.util.spec_from_file_location("requirement_runtime",SETUP / "python_runtime.py")
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    assert module.requirements_satisfied([requirement],{"packages":packages,"markers":module.default_environment()})[0] is want


@pytest.mark.parametrize("change,want", [(None,0),("missing",1),("version",1),("architecture",1),("variables",1)])
def test_environment_preflight_skips_only_satisfied_target_requirements(tmp_path, change, want):
    import shutil
    conda=shutil.which("conda")
    if not conda: pytest.skip("Conda base Python required for installer integration")
    base=subprocess.check_output([conda,"info","--base"],text=True).strip()
    python=Path(base) / "bin/python"
    prefix=tmp_path / "prefix"
    metadata=prefix / "conda-meta";metadata.mkdir(parents=True)
    record={"name":"demo","version":"2.1","build":"h0","build_number":0,"subdir":"osx-64","channel":"conda-forge"}
    if change=="version":record["version"]="1.0"
    if change=="architecture":record["subdir"]="osx-arm64"
    if change!="missing":(metadata / "demo.json").write_text(json.dumps(record))
    (metadata / "state").write_text(json.dumps({"env_vars":{"PYTHONNOUSERSITE":"0" if change=="variables" else "1"}}))
    manifest=tmp_path / "env.yml"
    manifest.write_text("variables: {PYTHONNOUSERSITE: '1'}\ndependencies: ['demo>=2,<3']\n")
    result=run("environment_health.py","--prefix",prefix,"--manifest",manifest,"--platform","osx-64",python=python)
    assert result.returncode==want,result.stdout+result.stderr


@pytest.mark.parametrize("payload", ["null", "[]", "3"])
def test_invalid_receipt_documents_are_rejected_without_crashing(native, payload):
    source, prefix, recipe, output, args = native
    destination=prefix / "share/postgwas/install-state"
    destination.mkdir(parents=True)
    (destination / "demo.json").write_text(payload)
    result=run("installation_state.py","check",*args)
    assert result.returncode==1
    assert "Traceback" not in result.stderr


@pytest.mark.parametrize("payload", ["[]", '{"demo": []}'])
def test_malformed_recipe_catalog_fails_safely(catalog_native, payload):
    source, prefix, recipe, output, args = catalog_native
    (source / "tools/setup/component_recipes.json").write_text(payload)
    result = run("installation_state.py", "check", *args)
    assert result.returncode == 1
    assert "catalog" in result.stdout
    assert "Traceback" not in result.stderr


def test_failed_download_preserves_existing_output_and_remains_uncached(tmp_path):
    cache, output = tmp_path / "cache", tmp_path / "output"
    output.write_bytes(b"previous valid file")
    expected = hashlib.sha256(b"expected").hexdigest()
    result = run("download_cache.py", "--cache-directory", cache, "--sha256", expected,
                 "--output", output, "--", sys.executable, "-c", "raise SystemExit(7)")
    assert result.returncode == 1
    assert output.read_bytes() == b"previous valid file"
    assert not list(cache.iterdir())


@pytest.mark.parametrize("plugins,missing", [("liftover", "split-vep"), ("liftover\nsplit-vep", None)])
def test_bcftools_verification_checks_plugins_inside_target_environment(tmp_path, plugins, missing):
    binary = tmp_path / "bin" / "bcftools"
    binary.parent.mkdir()
    binary.write_text(
        "#!/bin/bash\n"
        '[[ "$*" == "plugin -l" && -z "${BCFTOOLS_PLUGINS+x}" ]] || exit 2\n'
        'printf "%s\\n" "$TEST_BCFTOOLS_PLUGINS"\n'
    )
    binary.chmod(0o755)
    result = subprocess.run(
        ["bash", "-c", 'source "$1"; postgwas_verify_bcftools_plugins "$2"',
         "verify", str(SETUP / "recipes/bcftools.sh"), str(tmp_path)],
        env={**os.environ, "BCFTOOLS_PLUGINS": "/unrelated", "TEST_BCFTOOLS_PLUGINS": plugins},
        capture_output=True, text=True,
    )
    assert result.returncode == (1 if missing else 0)
    if missing:
        assert f"cannot load the {missing} plugin" in result.stderr
