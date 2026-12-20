"""Extract only numerical curves from the CC BY 4.0 datasets BATH-00638 / BATH-00664.

Source: Philip Salmon and Anita Zeidler, University of Bath, 2019.
https://doi.org/10.15125/BATH-00638 and https://doi.org/10.15125/BATH-00664. See BATH_DATA.md for transformations.
Run locally with the source directory as the only argument. This program
does not fetch or execute the Grace files.  It parses their text as data.
"""
from pathlib import Path
import csv
from hashlib import sha256
import sys

FILES = {
    '4': ('Fig4_GeSe3_partials_k-space_v2.agr',
          'f79f68637938d0b466c2f15fc4f993dc46ee9d55948c85ec29adc19a0384aa15'),
    '6': ('Fig6_GeSe3_gofr.agr',
          '8a94ca2c7e8a70132015ac665c8d3a0d944e2ee0616d90a2838a8fe25d9262a6'),
    '7': ('Fig7_GeSe4_partials_k-space_v3.agr',
          '01d747ffc7f23a1e6d197aca4a020ef4154c8e624e23ca59ce2d6c59d1687591'),
    '8': ('Fig8_GeSe4_gofr_v2.agr',
          'c02139bcfa06881e355a1c3c29ca5bc41c3042757e03bc559d6101ba702a72e4'),
    '11b': ('Fig11b_GeGe_ND_vs_MD_r-space_v2.agr',
            'a7d674d0f03204305d285473f5e7719ea5998e4bc01dc28e0ad520aedf518015'),
    '12b': ('Fig12b_GeSe_ND_vs_MD_r-space_v2.agr',
            '7fcbdd8e74039105bb9747f534852d768cad34a3eedd508fd7cea06d5b92e845'),
    '13b': ('Fig13b_SeSe_ND_vs_MD_r-space_v2.agr',
            '03094f64d35879d425dc996a8a2f2edb3021827614ff555dd028e3abe0932d84'),
}


# Logical indices in the extractor correspond to the first archive.
# The second release switched the figure numbers for 6 and 7. Its GeSe3
# real-space file contains new display data, but S6 through S8 are unchanged.
REVISED = dict(FILES)
REVISED['6'] = ('Fig7_GeSe3_gofr.agr',
                '8e624d713a1b5fce710d36c52b118f7086d3cdfda89c52aea9a6d3beae61f377')
REVISED['7'] = ('Fig6_GeSe4_partials_k-space_v3.agr', FILES['7'][1])


def read_grace(path, expected):
    src = path.read_bytes()
    if sha256(src).hexdigest() != expected:
        raise ValueError('Data version mismatch: ' + str(path))
    data = {}
    target = None
    for line in src.decode('latin1').splitlines():
        if line.startswith('@target'):
            target = int(line.split('.S')[1])
            data[target] = []
        elif line.startswith('&'):
            target = None
        elif target is not None and not line.startswith(('@','#')) and line.strip():
            data[target].append(tuple(map(float, line.split())))
    return data


def extract(root, dest):
    files = REVISED if (root / REVISED['6'][0]).is_file() else FILES
    data = {f: read_grace(root/name, digest) for f, (name, digest) in files.items()}
    series = {}
    for suffix, fig, sets, dup, offsets in (
            ('3', '6', [8,7,6], [8,7,7], [3,8,2]),
            ('4', '8', [5,4,6], [6,8,8], [6,15,4])):
        for pair, i, shift, f, j, alt in zip(
                ['GeGe','GeSe','SeSe'], sets, [6,3,0], ['11b','12b','13b'], dup, offsets):
            first, second = data[fig][i], data[f][j]
            assert len(first) == len(second) == 1024
            for (r, y), (s, z) in zip(first, second):
                assert r == s and abs(y-shift-z+alt) < 5.1e-7
            series['g' + suffix + '_' + pair] = [(r, y-shift, '') for r,y in first]
    for i in (2,4,5):
        series[f'g4_GeGe_MD{i}'] = [(r, y-6, '') for r,y in data['11b'][i]]
    for suffix, fig, shift in [('3','4',3.5), ('4','7',3)]:
        series['S' + suffix + '_GeGe'] = [(q,y-shift,err) for q,y,err in data[fig][0]]
    dest.parent.mkdir(parents=True, exist_ok=True)
    with dest.open('w', encoding='utf8', newline='') as out:
        writer = csv.writer(out, lineterminator='\n')
        writer.writerow(['series', 'r_A_or_q_invA', 'value', 'reported_error'])
        for key, values in series.items():
            for r,y,e in values:
                writer.writerow([key, f'{r:.10g}', f'{y:.12g}', e])


if __name__ == '__main__':
    extract(Path(sys.argv[1]), Path(__file__).parent / 'data' / 'bath_00638.csv')
