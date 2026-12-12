#!/usr/bin/env python3
"""Negative tests: each mutation of a valid certificate must be rejected by verify_cert.py.
Usage: python3 -I test_mutations.py VALID_TRUNC.t18c VALID_KAPPA.t18c"""
import sys, os, json, lzma, hashlib, tempfile
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import verify_cert as V

def write(hdr, arrs, path, rehash=True):
    body = b''
    for k in hdr['arrays']:
        a = np.asarray(arrs[k], dtype='<f8')
        if rehash:
            hdr['array_sha256'][k] = hashlib.sha256(a.tobytes()).hexdigest()
        b = a.view('<u8'); d1 = np.diff(b, prepend=np.uint64(0)); d2 = np.diff(d1, prepend=np.uint64(0))
        body += d2.astype('<u8').tobytes()
    open(path, 'wb').write(lzma.compress(json.dumps(hdr).encode() + b'\n' + body, preset=1))

def run(name, base, mutate, rehash=True):
    hdr, arrs = V.read_cert(base)
    arrs = {k: v.copy() for k, v in arrs.items()}
    hdr = json.loads(json.dumps(hdr))
    mutate(hdr, arrs)
    p = os.path.join(tempfile.mkdtemp(), 'm.t18c')
    write(hdr, arrs, p, rehash)
    try:
        r = V.verify(p)
        rejected = not r['ok']
        why = f"verified_sign={r['verified_sign']} claimed={r['claimed_sign']}"
    except V.VerifyError as ex:
        rejected, why = True, str(ex)
    print(json.dumps({'mutation': name, 'rejected': rejected, 'reason': why}), flush=True)
    return rejected

def first_nontrivial(hdr, arrs, i=0):
    x0, h = float.fromhex(hdr['x0']), float.fromhex(hdr['h'])
    x = x0 + h * np.arange(hdr['n'])
    k = int(np.nonzero(arrs[f'U{i}'] < x)[0][len(x) // 3 if False else 0])
    return int(np.nonzero((arrs[f'U{i}'] < x) & (np.arange(hdr['n']) > hdr['n'] // 2))[0][0])

def main(trunc, kappa):
    ok = True
    def m1(h, a):  # upper witness too small at a middle node
        k = first_nontrivial(h, a); a['U0'][k] *= 0.999
    def m2(h, a):  # lower witness too large
        k = h['n'] // 2; a['L1'][k] = a['L1'][k] * 1.001
    def m3(h, a):  # claimed sign flipped
        h['claimed_sign'] = -h['claimed_sign']
    def m4(h, a):  # too few chain steps for the upper chain
        h['n_upper'] = 1
    def m5(h, a):  # c_hi lowered on one node (cell test or monotonicity must fail)
        k = h['n'] // 2; a['chi0'][k] = a['chi0'][k - 1] * 0.98
    def m6(h, a):  # data corruption: one bit flipped, hash not updated
        a['clo0'][1000] = np.nextafter(a['clo0'][1000], 1.0)
    def m7(h, a):  # kappa too large
        h['kappa'] = (0.5).hex()
    def m8(h, a):  # c_lo raised above the witness L
        k = h['n'] // 2; a['clo1'][k:] = np.maximum(a['clo1'][k:], a['L1'][k] * 1.01)
    # version 2 additions (Gate 1 review, minor item 5 and M2)
    def m9(h, a):  # grid step zero
        h['h'] = (0.0).hex()
    def m10(h, a):  # grid starts above e_0 = 1/20, so k0 < 0
        h['x0'] = (0.0625).hex()
    def m11(h, a):  # interval certificate relabelled as a point certificate
        h['kind'] = 'point'
    def m12(h, a):  # chain step count beyond the int64 safety bound
        h['n_upper'] = 10 ** 13
    def m13(h, a):  # chain grid step zero
        h['ha'] = (0.0).hex()
    for name, base, f, rh in [('upper_witness_small', trunc, m1, True), ('lower_witness_large', trunc, m2, True),
                              ('claimed_sign_flipped', trunc, m3, True), ('chain_steps_1', trunc, m4, True),
                              ('chi_dip', trunc, m5, True), ('bitflip_no_rehash', trunc, m6, False),
                              ('kappa_too_large', kappa, m7, True), ('clo_raised', kappa, m8, True),
                              ('h_zero', trunc, m9, True), ('x0_above_e0', trunc, m10, True),
                              ('interval_as_point', trunc, m11, True), ('chain_steps_overflow', trunc, m12, True),
                              ('ha_zero', trunc, m13, True)]:
        ok &= run(name, base, f, rh)
    print('ALL_MUTATIONS_REJECTED' if ok else 'SOME_MUTATION_ACCEPTED')

if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
