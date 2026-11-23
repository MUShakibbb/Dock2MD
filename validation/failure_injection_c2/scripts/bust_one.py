"""PoseBusters 0.6.5, redock config, one pose. Usage: bust_one.py <pred.sdf> <true.sdf> <protein.pdb> <out.csv>"""
import sys
from posebusters import PoseBusters
pred, true, prot, out = sys.argv[1:5]
df = PoseBusters(config="redock").bust(pred, true, prot, full_report=False)
df.to_csv(out)
print(df.T.to_string())
