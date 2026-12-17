"""Relink a completed SW4 build with the passive FP32 Gauss hill test observer."""

import argparse
import hashlib
import json
from pathlib import Path
import shlex
import subprocess
import tempfile


def run(command, build):
    subprocess.run(command, cwd=build, check=True)


def output(command, build):
    return subprocess.check_output(command, cwd=build, text=True)


def ninja_rules(build):
    records = json.loads((build / "compile_commands.json").read_text())
    flags, = [shlex.split(item["command"]) for item in records
              if Path(item["file"]).name in ("solve.C", "solve.cu")]
    if flags[-5:-3] == ["-rdc=true", "-c"] and flags[-2] == "-o":
        flags = flags[:-5] + ["-rdc=false"]
        library = "libsw4_gpu.a"
    elif flags[-4] == "-o" and flags[-2] == "-c":
        flags = flags[:-4] + ["-x", "c++"]
        library = "libsw4_native.a"
    else:
        raise ValueError("Unrecognized SW4 Ninja compile rule")
    link, = [line for line in output(["ninja", "-t", "commands", "bin/sw4"], build).splitlines()
             if " -o bin/sw4 " in line]
    return flags, shlex.split(next(part for part in link.split(" && ") if " -o bin/sw4 " in part)), library


def make_rules(build, logfile):
    lines = logfile.read_text().splitlines()
    prefix = "cd " + build.name + ";"
    compile_line, = [line for line in lines if line.startswith(prefix) and " -c ../src/EW.C" in line]
    link_line, = [line for line in lines if line.startswith(prefix) and " -o sw4 " in line]
    flags = shlex.split(compile_line.partition(";")[2])
    if flags[-2:] != ["-c", "../src/EW.C"]:
        raise ValueError("Unrecognized SW4 Make compile rule")
    cuda = Path(flags[0]).name == "nvcc"
    flags = [f for f in flags[:-2] if f not in ("-dc", "-rdc=true")]
    flags += ["-x", "cu", "-rdc=false"] if cuda else ["-x", "c++"]
    return flags, shlex.split(link_line.partition(";")[2]), "EW.o"


def hash_file(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def link(build, destination, make_log):
    if destination.exists() or destination.is_symlink():
        raise ValueError("Choose a new test executable path")
    destination.parent.mkdir(exist_ok=True, parents=True)
    flags, link_command, library = make_rules(build, make_log) if make_log else ninja_rules(build)
    symbol, = [line.split()[-1] for line in output(["nm", "-g", "--defined-only", library], build).splitlines()
               if " T _ZN2EW16normOfDifferenceE" in line]
    pos = link_command.index("-o") + 1
    stock = build / link_command[pos]
    observer = Path(__file__).resolve().with_name("capture_fp32_curved.cu")
    with tempfile.TemporaryDirectory(dir=destination.parent) as td:
        temporary = Path(td)
        relinked = temporary / "stock"
        link_command[pos] = str(relinked)
        run(link_command, build)
        if hash_file(relinked) != hash_file(stock):
            raise ValueError("Re-link did not reproduce the original executable")
        obj = temporary / "field-observer.o"
        run(flags + ['-DSYMBOL="{}"'.format(symbol), "-c", str(observer), "-o", str(obj)], build)
        link_command[pos] = str(temporary / "observed")
        run(link_command[:1] + ["-Wl,--wrap=" + symbol, str(obj)] + link_command[1:], build)
        if " T __wrap_" + symbol not in output(["nm", temporary / "observed"], build):
            raise ValueError("Missing endpoint observer symbol")
        (temporary / "observed").rename(destination)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    parser.add_argument("destination", type=Path)
    parser.add_argument("--make-log", type=Path)
    args = parser.parse_args()
    link(args.build.resolve(strict=True), args.destination.absolute(), args.make_log)
