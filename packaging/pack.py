#!/usr/bin/env python3
"""Everything by which agents and people can install YAEMS, made from the release archives. Publishes nothing.

  packaging/pack.py ARCHIVES OUT     ARCHIVES: folder with yaems-macos-arm64.tar.gz and so on, or any part of them

OUT gets npm/*.tgz (one package for each system and `@remdemango/yaems`, which picks among them), and *.mcpb for Claude
Desktop. The version comes from Cargo.toml; Cargo.toml, the plugin and server.json must agree on it.
"""
import json, os, pathlib, re, shutil, subprocess, sys, tarfile, tempfile, zipfile

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
REPO = "https://github.com/quarterwave0/yaems"
# Name of the archive: how node calls the system and the processor, and the program in it.
SYSTEMS = {"macos-arm64": ("darwin", "arm64", "yaems"), "linux-x64": ("linux", "x64", "yaems"), "windows-x64": ("win32", "x64", "yaems.exe")}
ABOUT = "RF simulation for PCBs, built for AI agents: S-parameters of traces, filters and antennas, tuning, line impedance and voltage drop, over MCP"


def version():
    return re.search(r'^version = "(.+?)"', (ROOT / "Cargo.toml").read_text(), re.M)[1]


def write(path, data):
    path.write_text(json.dumps(data, indent=2) + "\n")


def unpack(archive, to):
    """The folder in an archive that this repository's release build made."""
    if archive.suffix == ".zip":
        zipfile.ZipFile(archive).extractall(to)
    else:
        tarfile.open(archive).extractall(to, filter="data")
    return next(to.iterdir())


def npm(folder, out):
    out.mkdir(parents=True, exist_ok=True)
    # On Windows npm is a script, which only a shell finds.
    subprocess.run(["npm", "pack", "--silent", "--pack-destination", str(out)], cwd=folder, check=True, shell=os.name == "nt")


def common(v):
    return {"version": v, "license": "MIT", "repository": {"type": "git", "url": f"git+{REPO}.git"}, "homepage": REPO}


def bundle(full, out, name, system, program, v):
    """For Claude Desktop, a zip with a manifest. It has no field for the processor, so there is one for each system."""
    run = "${__dirname}/server/" + program
    manifest = {
        "manifest_version": "0.3", "name": "yaems", "display_name": "YAEMS", "version": v, "description": ABOUT, "author": {"name": "The YAEMS authors"}, "license": "MIT",
        "repository": {"type": "git", "url": f"{REPO}.git"},
        "server": {"type": "binary", "entry_point": f"server/{program}", "mcp_config": {"command": run, "args": ["mcp"], "env": {}}},
        "tools": [{"name": t["name"], "description": t["description"].split(". ")[0]} for t in json.loads((ROOT / "schema/tools.json").read_text())],
        "compatibility": {"platforms": [system]},
    }
    with zipfile.ZipFile(out / f"yaems-{name}.mcpb", "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr("manifest.json", json.dumps(manifest, indent=2))
        z.write(full / program, f"server/{program}")
        for f in ("LICENSE", "THIRD_PARTY.txt"):
            z.write(full / f, f)


def agree(v):
    """Every file that names a version must name this one."""
    for f in ("packaging/plugin/.claude-plugin/plugin.json", "packaging/plugin/.mcp.json", "packaging/plugin/skills/rf-pcb/SKILL.md", "packaging/server.json"):
        for x in re.findall(r'"version": "(.+?)"|yaems@([\d.]+\d)', (ROOT / f).read_text()):
            if "".join(x) != v:
                sys.exit(f"{f} says version {''.join(x)}, Cargo.toml {v}")


def main():
    archives, out, v = pathlib.Path(sys.argv[1]).resolve(), pathlib.Path(sys.argv[2]).resolve(), version()
    out.mkdir(parents=True, exist_ok=True)
    made = []
    agree(v)
    for name, (system, cpu, program) in SYSTEMS.items():
        found = list(archives.rglob(f"yaems-{name}.*"))
        if not found:
            print(f"no archive for {name}")
            continue
        with tempfile.TemporaryDirectory() as tmp:
            tmp = pathlib.Path(tmp)
            (tmp / "in").mkdir()
            full = unpack(found[0], tmp / "in")
            os.chmod(full / program, 0o755)
            package = tmp / f"yaems-{system}-{cpu}"
            package.mkdir()
            for f in (program, "LICENSE", "THIRD_PARTY.txt"):
                shutil.copy2(full / f, package / f)
            extra = {"libc": ["glibc"]} if system == "linux" else {}
            write(package / "package.json", {"name": package.name, **common(v), "description": f"The program of yaems for {system} {cpu}", "os": [system], "cpu": [cpu], **extra, "files": [program, "THIRD_PARTY.txt"], "preferUnplugged": True})
            npm(package, out / "npm")
            made.append(package.name)
            bundle(full, out, name, system, program, v)
    with tempfile.TemporaryDirectory() as tmp:
        tmp = pathlib.Path(tmp)
        shutil.copy2(HERE / "npm/yaems.js", tmp)
        for f in ("README.md", "LICENSE"):
            shutil.copy2(ROOT / f, tmp)
        write(tmp / "package.json", {"name": "@remdemango/yaems", "publishConfig": {"access": "public"}, **common(v), "description": ABOUT, "mcpName": "io.github.quarterwave0/yaems", "bin": {"yaems": "yaems.js"}, "files": ["yaems.js"], "engines": {"node": ">=18"}, "keywords": ["mcp", "rf", "pcb", "electromagnetics", "antenna", "s-parameters"], "optionalDependencies": {f"yaems-{s}-{c}": v for s, c, _ in SYSTEMS.values()}})
        npm(tmp, out / "npm")
    print(f"{v}: " + ", ".join(sorted(str(p.relative_to(out)) for p in out.rglob("*.*") if p.is_file())))


main()
