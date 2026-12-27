"""Re-apply the correct quotient (exactly (t+1)^4) to the stored hits."""
import json,collections
from falsify_single import analyse
from slopes import HERE
for f in ("mixed_slice_single_mutation.json",):
    for x in json.load(open(HERE/f)):
        print(x["mutation"],"total Q",analyse({int(k):v for k,v in x["D"].items()})[1])
