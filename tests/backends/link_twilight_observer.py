"""Relink a trusted, completed SW4 Ninja build for paired endpoint tests only."""
import argparse
import filecmp
import json
import os
from pathlib import Path
import shlex
import subprocess
import tempfile


def link(build, output):
    def query(*args):
        return subprocess.check_output(args, cwd=build, text=True).splitlines()

    commands = json.loads((build/'compile_commands.json').read_text())
    line, = [shlex.split(c['command']) for c in commands
             if Path(c['file']).name in ('solve.C', 'solve.cu')]
    # Compile just a host wrapper with the actual EW/Sarray ABI and precision.
    if line[-5:-3] == ['-rdc=true', '-c'] and line[-2] == '-o':
        flags = line[:-5]+['-rdc=false']
        library = 'libsw4_gpu.a'
    elif line[-4] == '-o' and line[-2] == '-c' and line[-1].endswith('/solve.C'):
        flags = line[:-4]+['-x', 'c++']
        library = 'libsw4_native.a'
    else:
        raise ValueError('Expected the Unified OpenMP or CUDA Ninja compile rule')
    symbol, = [s.split()[-1] for s in query('nm', '-g', '--defined-only', library)
               if ' T _ZN2EW16normOfDifferenceE' in s]
    rule = shlex.split(query('ninja', '-t', 'commands', 'bin/sw4')[-1])
    if rule[:2] != [':', '&&'] or rule[-2:] != ['&&', ':'] or library not in rule:
        raise ValueError('Unexpected SW4 link rule')
    argv = rule[2:-2]
    dest = argv.index('-o')+1
    if argv[dest] != 'bin/sw4' or output.exists() or output.is_symlink():
        raise ValueError('Expected bin/sw4 and a new, separate output path')
    source = Path(__file__).resolve().with_name('capture_twilight.cu').resolve(strict=True)
    with tempfile.TemporaryDirectory(dir=output.parent) as temp:
        obj = str(Path(temp)/'capture.o')
        argv[dest] = str(Path(temp)/'stock')
        subprocess.run(argv, check=True, cwd=build)
        if not filecmp.cmp(build/'bin/sw4', argv[dest], shallow=False):
            raise ValueError('Re-link does not reproduce the original SW4 binary')
        subprocess.run(flags+[f'-DSYMBOL="{symbol}"', '-c', str(source), '-o', obj],
                       check=True, cwd=build)
        argv[dest] = str(Path(temp)/'observed')
        subprocess.run([argv[0], '-Wl,--wrap='+symbol, obj]+argv[1:], check=True, cwd=build)
        if not any(s.endswith(' T __wrap_'+symbol) for s in query('nm', argv[dest])):
            raise ValueError('Missing endpoint observer')
        os.link(argv[dest], output)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('build', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    link(args.build.resolve(strict=True), args.output.absolute())
