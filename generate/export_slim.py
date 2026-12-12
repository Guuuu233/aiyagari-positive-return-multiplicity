"""Export the 36 stage-B certificates (32 interval + 4 point) into a slim, lossless format
read by verify_cert.py.  Run once by the executor; the verifier never imports this file.

.t18c format (lzma/xz stream):
  line 1: JSON header terminated by b'\n'
  then, for each name in header['arrays'] (each of length header['n']):
      n little-endian uint64 words = second differences (mod 2^64) of the float64 bit patterns
Decoding: bits = cumsum(cumsum(words)) mod 2^64, viewed as float64.  Lossless.
"""
import sys, os, json, hashlib, lzma
import numpy as np

RES = os.path.dirname(os.path.abspath(__file__))
DD = os.environ.get('T18_WORK_DIR', os.path.join(os.path.dirname(os.path.abspath(__file__)), 'work'))
ARR = ['chi0', 'chi1', 'clo0', 'clo1', 'U0', 'U1', 'L0', 'L1']

def encode(a):
    b = np.ascontiguousarray(a, dtype='<f8').view('<u8')
    d1 = np.diff(b, prepend=np.uint64(0))
    d2 = np.diff(d1, prepend=np.uint64(0))
    return d2.astype('<u8').tobytes()

def decode(raw, n):
    d = np.frombuffer(raw, dtype='<u8', count=n)
    return np.cumsum(np.cumsum(d, dtype=np.uint64), dtype=np.uint64).view('<f8')

def main(outdir):
    os.makedirs(outdir, exist_ok=True)
    cov = json.load(open(os.path.join(RES, 'coverage_final_v1.json')))
    pts = json.load(open(os.path.join(RES, 'certiv_points_v1_out.json')))
    items = [(r['Ra'], r['Rb'], r['regime'], -1, 'interval') for r in cov['intervals']]
    items += [(r['Ra'], r['Rb'], r['regime'], r['Z_sign_certified'], 'point') for r in pts['results']]
    manifest = []
    for Ra, Rb, regime, sign, kind in items:
        src = f"{DD}/certiv_{Ra:.10f}_{Rb:.10f}.npz"
        z = np.load(src)
        assert str(z['regime']) == regime and float(z['Ra']) == Ra and float(z['Rb']) == Rb
        n = int(z['n'])
        hdr = {'format': 't18c-1', 'kind': kind, 'claimed_sign': int(sign), 'regime': regime,
               'Ra': float(Ra).hex(), 'Rb': float(Rb).hex(),
               'x0': float(z['x0']).hex(), 'h': float(z['h']).hex(), 'n': n,
               'kappa': float(z['kap']).hex(), 'ha': float(z['ha']).hex(), 'Na': int(z['Na']),
               'n_upper': int(z['nup']), 'n_lower': int(z['nlo']), 'arrays': ARR,
               'array_sha256': {}}
        body = b''
        for k in ARR:
            a = np.asarray(z[k], dtype=np.float64)
            assert a.shape == (n,) and np.all(np.isfinite(a)), (src, k)
            hdr['array_sha256'][k] = hashlib.sha256(a.astype('<f8').tobytes()).hexdigest()
            enc = encode(a)
            assert np.array_equal(decode(enc, n).view('<u8'), a.view('<u8'))
            body += enc
        data = lzma.compress(json.dumps(hdr).encode() + b'\n' + body, preset=9)
        name = f"cert_{Ra:.10f}_{Rb:.10f}.t18c"
        open(os.path.join(outdir, name), 'wb').write(data)
        manifest.append({'file': name, 'kind': kind, 'regime': regime, 'Ra': Ra, 'Rb': Rb, 'claimed_sign': int(sign),
                         'bytes': len(data), 'sha256': hashlib.sha256(data).hexdigest(),
                         'source_npz': os.path.basename(src), 'source_npz_sha256': hashlib.sha256(open(src, 'rb').read()).hexdigest()})
        print(name, len(data), flush=True)
    json.dump({'certificates': manifest}, open(os.path.join(outdir, 'MANIFEST.json'), 'w'), indent=1)

if __name__ == '__main__':
    main(sys.argv[1])
