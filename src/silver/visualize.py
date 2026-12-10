"""Turn an ASE trajectory into a standalone HTML animation (3Dmol.js).

Usage: uv run python -m silver.visualize results/02_sc_stability/sc_relaxed.traj results/02_sc_stability/collapse.html
Open the HTML in any browser (Mac or iPad); drag to rotate, scroll to zoom.
"""

import io
import sys

from ase.io import read, write

MAX_FRAMES = 80  # keep the file small; the collapse is smooth enough

TEMPLATE = """<!DOCTYPE html>
<html><head><meta charset="utf-8"><title>{title}</title>
<script src="https://cdn.jsdelivr.net/npm/3dmol@2/build/3Dmol-min.js"></script>
<style>body{{margin:0;font-family:system-ui;background:#111;color:#ddd}}
#v{{width:100vw;height:92vh;position:relative}}p{{margin:8px 12px}}</style>
</head><body><p>{title} - {n} frames, looping</p><div id="v"></div>
<script>
const xyz = `{xyz}`;
const viewer = $3Dmol.createViewer("v", {{backgroundColor: "#111"}});
viewer.addModelsAsFrames(xyz, "xyz");
viewer.setStyle({{}}, {{sphere: {{scale: 0.35, colorscheme: "Jmol"}}, stick: {{radius: 0.08, colorscheme: "Jmol"}}}});
viewer.zoomTo();
viewer.animate({{loop: "forward", interval: 80}});
viewer.render();
</script></body></html>
"""


def main(traj_path: str, html_path: str):
    frames = read(traj_path, index=":")
    step = max(1, len(frames) // MAX_FRAMES)
    picked = frames[::step] + [frames[-1]]
    buf = io.StringIO()
    write(buf, picked, format="xyz")
    html = TEMPLATE.format(title=traj_path, n=len(picked), xyz=buf.getvalue())
    with open(html_path, "w") as f:
        f.write(html)
    print(f"wrote {html_path} ({len(picked)} of {len(frames)} frames)")


if __name__ == "__main__":
    main(*sys.argv[1:3])
