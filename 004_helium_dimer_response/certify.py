"""Exact rational contractions of archived IEEE binary64 values."""
import ast
import hashlib
import json
import struct
import zipfile

if not __debug__:
    raise RuntimeError("Assertions required")
from fractions import Fraction as F
from pathlib import Path

root = Path(__file__).resolve().parent
sample = root / "he2_56.npz"
assert hashlib.sha256(sample.read_bytes()).hexdigest() == "f9857cce2cdb8c7e22402760fd8f52149d60243eff4810f71b2acf6831bde23b"

def array(name):
    with zipfile.ZipFile(sample) as z:
        data = z.read(name + ".npy")
    assert data[:8] == b"\x93NUMPY\x01\x00"
    length = int.from_bytes(data[8:10], "little")
    meta = ast.literal_eval(data[10:10+length].decode("ascii"))
    assert meta["descr"] == "<f8" and not meta["fortran_order"]
    # Decode IEEE sign, exponent and mantissa as integers, without floating arithmetic.
    result = []
    for (bits,) in struct.iter_unpack("<Q", data[10+length:]):
        exponent = (bits >> 52) & 2047
        assert exponent != 2047
        mantissa = bits & ((1<<52)-1)
        if exponent:
            mantissa += 1<<52
        power = max(exponent, 1)-1075
        result.append((-1 if bits>>63 else 1)*F(mantissa)*F(2)**power)
    return result

n = 18
size = n*n
idx = [0, 2, 3]
ops = array("operators")
dm = array("dm_fci")
energies = array("energy_fci")
fields = array("field")
# Use the nominal decimal steps after verifying stored binary steps.
h = F(1,1000)
for j, axis in enumerate(idx):
    for k, t in enumerate([h,-h,h/2,-h/2]):
        row = 1+4*j+k
        assert abs(fields[4*row+axis]-t) < F(1,10**18)
        assert all(fields[4*row+a] == 0 for a in range(4) if a!=axis)

def matrix(step):
    return [[-sum(ops[a*size+i*n+k] *
                  (dm[(1+4*j+step)*size+k*n+i]-dm[(2+4*j+step)*size+k*n+i])
                  for i in range(n) for k in range(n))/(2*h/(1 if step==0 else 2))
             for j in range(3)] for a in idx]

def split(K):
    a, b, e = K[0][0], (K[0][1]+K[1][0])/2, K[1][1]
    x, z = K[2][:2]
    det = a*e-b*b
    assert a > 0 and det > 0
    c = [(e*x-b*z)/det,(a*z-b*x)/det]
    p = x*c[0]+z*c[1]
    d = K[2][2]
    assert d > p > 0
    assert F("0.9857") < (d-p)/d < F("0.9859")
    return p,d,c

coarse, fine = matrix(0), matrix(2)
K = [[(4*f-c)/3 for f,c in zip(fr,cr)] for fr,cr in zip(fine,coarse)]
for M in (K, fine):
    p,d,c = split(M)
    print("remaining percent", str((10**8*(d-p))//d) + ' / 10^6')
p,d,c = split(K)
assert abs(K[1][2]-K[2][1]) < F("0.000001")
energy = (4*(2*energies[0]-energies[11]-energies[12])/(h/2)**2 -(2*energies[0]-energies[9]-energies[10])/h**2)/3
assert abs(energy-d) < F("0.000001")
direct = json.loads((root/"direct.json").read_text(),parse_float=F)
assert len(direct["steps"]) == 3
for j,s in enumerate(direct["steps"]):
    t = s["plus"]["t"]
    assert s["minus"]["t"] == -t
    response = [(a-b)/(2*t) for a,b in zip(s["plus"]["q"],s["minus"]["q"])]
    curvature = (2*direct["base"]["E"]-s["plus"]["E"]-s["minus"]["E"])/t**2
    assert sum(x*x for x in response[:3]) < F("0.00000004")**2
    assert abs(response[3]-curvature) < F("0.0000002")
    assert abs(response[3]-(d-p)) < F("0.000001")
    assert F("0.9857") < response[3]/d < F("0.9859")
    assert all(v["converged"] and v["residual"]<F("0.00000000004") for v in [direct["base"],s["plus"],s["minus"]])
    print("direct finite step",t,"response",str(response[3]),"curvature",str(curvature))
print("CERTIFIED: archived He2 aug-cc-pVDZ finite-field rational contractions and direct residual response (98.57--98.59 percent); no continuum or zero-step error bound")
