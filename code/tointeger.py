# x (doubles, max 1 per sector pair) -> uint64 = ceil(x * 2^44), at least 1; also prints suggested P for a given ratio
import sys, array, math
src, dst = sys.argv[1], sys.argv[2]
a = array.array('d'); a.frombytes(open(src,'rb').read())
out = array.array('Q', (max(1, math.ceil(v * 2**44)) for v in a))
open(dst,'wb').write(out.tobytes()); print("RESULT tointeger", len(out), "entries, min", min(out), "max", max(out))
