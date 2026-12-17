"""Compare Java with the upstream PretextMap 0.1.9 contrast function on generated images."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import random
import subprocess
import tempfile

COMMIT = '58b6007ecfc5efa3e5d04e1b06851f77dbc83a8b'
SOURCES = {
    'PretextMap.cpp': '4e26ce5da5630a8ff0ec4fd9dff09b6c816359354e60646ffa3cc758dc4bea15',
    'Header.h': '4d03b439a9de9043f31b8a88daf28152d5edb8f36db1a181407a47c080df86f7',
}


def sha(data):
    return hashlib.sha256(data).hexdigest()


def check(condition, message):
    if not condition:
        raise ValueError(message)


def cases():
    rng = random.Random(917)
    for tag, n in [('viewer', 32), ('cutoff', 16), ('empty_axis', 64), ('zero_diag', 128),
                   ('max_count', 32), ('staircase', 128), ('dense', 64), ('sparse', 256),
                   ('skew', 512)] + [('random_' + str(i), 32 << (i % 4)) for i in range(10)]:
        values = [[0] * n for _ in range(n)]
        for i in range(n):
            for j in range(i, n):
                if tag == 'viewer':
                    v = 1600 if i == j else 0 if (i + j) % 7 == 0 else 1 + (i * 43 + j * 17) % 200
                elif tag == 'cutoff':
                    r = i * (2 * n - 1 - i) // 2 + j - i
                    v = 1600 if i == j else r if r <= 43 else 0
                elif tag == 'max_count':
                    v = 65535 if i == j else rng.choice([0, 1, 2, 19, 188, 60000, 65535])
                elif tag == 'empty_axis' and i == 0:
                    v = 0
                elif tag == 'zero_diag' and i == j:
                    v = 0
                elif tag == 'staircase':
                    v = 1 << (i % 16) if i == j else (i * j) % 5
                elif tag == 'skew':
                    v = 40000 if i == j else 20 if j % 19 else rng.randrange(3000)
                elif tag == 'sparse':
                    v = 0 if rng.randrange(100) else rng.randrange(65536)
                else:
                    v = rng.randrange(1 if tag == 'dense' else 0, 65536)
                    if tag != 'dense' and rng.randrange(4) == 0:
                        v = 0
                values[i][j] = values[j][i] = v
        yield tag, values


def matrix(values):
    labels = ['b' + str(i) for i in range(len(values))]
    lines = ['bin\t' + '\t'.join(labels)]
    for label, row in zip(labels, values):
        lines.append(label + '\t' + '\t'.join(map(str, row)))
    return ('\n'.join(lines) + '\n').encode()


def harness(folder):
    def read(name):
        source = (folder / name).read_bytes()
        check(sha(source) == SOURCES[name], 'Use the pinned unmodified ' + name)
        return source.decode('utf-8')

    header = read('Header.h')
    program = read('PretextMap.cpp')
    macros = [line for line in header.splitlines() if line.startswith(
        ('#define Min(', '#define Max(', '#define ForLoop(', '#define ForLoop2('))]
    start = header.index('HighestSetBit(u32 data)')
    highest = header[start:header.index('\n}', start) + 2]
    start = program.index('#define Contrast_Histogram_Cutoff_Slope')
    contrast = program[start:program.index('\n}', start) + 2]
    return '''
#include <cmath>
#include <cstdint>
#include <iostream>
#include <vector>
using u16 = uint16_t;
using u32 = uint32_t;
using f32 = float;
#define global_function static
#define u16_max 65535
#define u08_max 255
#define Pixel_Resolution(depth) (1 << (depth))
u32 Max_Image_Depth, *Image_Histograms[1];
u16 **Images[1];
f32 *Image_Norm_Scalars[1];
''' + '\n'.join(macros) + '\nstatic u32 ' + highest + '\n' + contrast + '''
int main() {
    u32 depth;
    if (!(std::cin >> depth) || depth > 10) return 2;
    Max_Image_Depth = depth;
    u32 n = 1u << depth;
    std::vector<u16*> row(n);
    std::vector<u16> data(n * (n + 1) / 2);
    u32 cursor = 0;
    for (u32 y = 0; y < n; ++y) {
        row[y] = &data[cursor];
        for (u32 x = y; x < n; ++x)
            if (!(std::cin >> data[cursor++])) return 2;
    }
    std::vector<u32> hist(256);
    std::vector<f32> norm(n);
    Images[0] = row.data();
    Image_Histograms[0] = hist.data();
    Image_Norm_Scalars[0] = norm.data();
    u32 level = 0;
    ContrastEqualisation(&level);
    for (u32 y = 0; y < n; ++y)
        for (u32 x = 0; x < n; ++x)
            std::cout.put(static_cast<unsigned char>(x >= y ? row[y][x-y] : row[x][y-x]));
    return !std::cout.good();
}
'''


def results(args, folder):
    if args.source:
        binary = folder / 'reference'
        flags = ['-std=c++17', '-O2', '-fno-fast-math', '-ffp-contract=off',
                 '-fsanitize=undefined,float-cast-overflow,float-divide-by-zero',
                 '-fno-sanitize-recover=all']
        cpp = harness(args.source)
        subprocess.run([args.compiler, *flags, '-x', 'c++', '-', '-o', str(binary)],
                       input=cpp.encode(), check=True)
        info = dict(compiler=subprocess.check_output([args.compiler, '--version']).decode().splitlines()[0],
                    flags=flags, harness_sha256=sha(cpp.encode()))
    else:
        check(args.jar is not None, 'Pass --jar with --baseline')
        baseline = json.loads(args.baseline.read_text())
        check(baseline['commit'] == COMMIT and baseline['sources'] == SOURCES, 'Incorrect comparison source')
        info = dict(jar_sha256=sha(args.jar.read_bytes()), baseline_sha256=sha(args.baseline.read_bytes()))
    report = {}
    for name, values in cases():
        n = len(values)
        raw = matrix(values)
        if args.source:
            upper = [str(int(math.log2(n)))] + [' '.join(map(str, r[i:])) for i, r in enumerate(values)]
            result = subprocess.check_output([str(binary)], input='\n'.join(upper).encode())
            check(len(result) == n * n, name + ' wrong upstream image size')
            levels = [list(result[i:i+n]) for i in range(0, len(result), n)]
            encoded = matrix(levels)
        else:
            path = folder / (name + '.tsv')
            path.write_bytes(raw)
            dest = folder / name
            subprocess.run([args.java, '-jar', str(args.jar), 'pretext-map', 'contrast',
                            '--input', str(path), '--out', str(dest), '--no-config'], check=True)
            status = json.loads((dest / 'analysis-status.json').read_text())
            check(status == {'status': 'completed', 'exit_code': 0}, name + ' ' + str(status))
            encoded = (dest / 'levels.tsv').read_bytes()
            levels = [list(map(int, line.split('\t')[1:])) for line in encoded.decode().splitlines()[1:]]
        check(len(levels) == n and all(len(r) == n for r in levels), name + ' wrong dimensions')
        check(all(levels[i][j] == levels[j][i] for i in range(n) for j in range(i)), name + ' asymmetric')
        report[name] = dict(pixels=n*n, input_sha256=sha(raw), levels_sha256=sha(encoded),
                            first_row=levels[0][:12], distinct=len(set().union(*map(set, levels))))
        if args.baseline:
            check(report[name] == baseline['cases'][name], 'Image mismatch for ' + name)
    if args.baseline:
        check(report == baseline['cases'], 'Case set differs')
    return dict(commit=COMMIT, sources=SOURCES, cases=report,
                pixels=sum(case['pixels'] for case in report.values()), **info)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument('--source', type=Path, help='directory with the pinned C++ and header')
    source.add_argument('--baseline', type=Path, help='JSON from the source comparison')
    parser.add_argument('--compiler', default='g++')
    parser.add_argument('--java', default='java')
    parser.add_argument('--jar', type=Path)
    parser.add_argument('--out', required=True, type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as directory:
        data = results(args, Path(directory))
    with args.out.open('x') as output:
        json.dump(data, output, indent=2)
        output.write('\n')
    print(len(data['cases']), 'matrices,', data['pixels'], 'pixels')


if __name__ == '__main__':
    main()
