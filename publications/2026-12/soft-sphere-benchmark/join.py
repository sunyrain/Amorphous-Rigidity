"""Reassemble and verify the measured time series. Requires only Python 3."""
from pathlib import Path
from hashlib import sha256
import sys
here = Path(__file__).resolve().parent
src = Path(sys.argv[1]) if len(sys.argv)>1 else here
dst = here / "observables.npz"
files = {'observables.npz.part01': 'aa58f96e42173632e3d88a6cdb428dd1db7809d082c4c5386b483052fbbeb538', 'observables.npz.part02': 'e8c37cc00bebb69aab5644ff446bbbd7ba91970c2c261ead84bfd550ca253cf9', 'observables.npz.part03': 'ba80efa238594605e368379dd7af797718c90ab497ad80c32cace0e26c4b9a99', 'observables.npz.part04': 'c01bbbd29892377e33899224322c2a3291fda90f74d3ebfbafaa8615dfcebca3', 'observables.npz.part05': '31c74195f3b445e122156370707eb5c7acfbe06dcf3c2f9e16e49e397840dc2f', 'observables.npz.part06': 'ff10486c68db02bfc5fb9c4f0e96725c06a004afdacf25426dbb9a296e2df1e1', 'observables.npz.part07': '5160488b8288140f4e91c4bd609a46aacc88003939f5eddb2bc09f77dbba1bb3', 'observables.npz.part08': '54c5375569ddd340f3ccb019583e0416ca080b683917aca05c854d209389598a', 'observables.npz.part09': '6929020b18aab7946fb79a9587dcacc886ad41a081764181082dd65893432947', 'observables.npz.part10': '42490a9b511d8d97c1e30c1b5143f0c4834963ea00ae2a6d1c24940c3a617fac', 'observables.npz.part11': '0fdfb95250dc28518866c7049c4059029bc19d4cf4f9ef7da7aad0b82998a7e7', 'observables.npz.part12': 'aaf783569c7edebee0a3a978ccd6065c493250d83cf869d6b8af31c69cafb20a'}
expected = "75c1db104801270c28e318495513cb106dccd7b0b5a82ed18020d32a81874d36"
data = bytearray()
for name,digest in files.items():
    block = (src / name).read_bytes()
    if sha256(block).hexdigest() != digest:
        raise ValueError("Invalid part: "+name)
    data.extend(block)
if sha256(data).hexdigest()!=expected:
    raise ValueError("Incorrect final digest")
if dst.exists():
    if dst.read_bytes() != data:
        raise FileExistsError("An unrelated file already exists: "+str(dst))
else:
    with dst.open("xb") as out:
        out.write(data)
print(dst.name, len(data), "bytes, verified", expected)
