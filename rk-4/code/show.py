"""Print an audit CSV (one or more events) as aligned key/value columns."""
import sys
import pandas as pd
ds = [pd.read_csv(f) for f in sys.argv[1:]]
d = pd.concat(ds).set_index("source_id").T
with pd.option_context("display.max_rows", 500, "display.width", 250):
    print(d.to_string(float_format=lambda x: f"{x:.3f}"))
