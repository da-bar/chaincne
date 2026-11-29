"""Write the chaincne metro map: python3 -I docs/images/chaincne_metro_map.py docs/images/chaincne_metro_map.svg

The map is drawn from the coordinates below; update the stations when the pipeline changes (planned steps are
grey and dashed)."""
import sys

W, H = 1360, 890
FONT = "Helvetica Neue, Helvetica, Arial, sans-serif"
INK = "#1f1f1f"
MUTED = "#5f5f5f"
PLANNED = "#9a9a9a"
TRUNK = "#3d3d3d"
LIFT = "#56B4E9"

# Okabe-Ito colours, one per aligner line
LINES = [
    # key, label, colour, y
    ("last", "LAST (default)", "#0072B2", 150),
    ("lastz", "LASTZ", "#E69F00", 205),
    ("mummer", "MUMmer4", "#009E73", 260),
    ("minimap2", "minimap2", "#D55E00", 315),
    ("input", "MAF / PSL input", "#CC79A7", 370),
]
Y = {k: y for k, _, _, y in LINES}
COL = {k: c for k, _, c, _ in LINES}
TRUNK_Y = 260
X_START, X_PREP, X_CONV, X_JOIN = 70, 222, 600, 740

out = []
add = out.append


def text(x, y, s, size=12, anchor="middle", weight="normal", fill=INK, style="normal"):
    s = s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
    add(f'<text x="{x}" y="{y}" font-size="{size}" text-anchor="{anchor}" font-weight="{weight}" '
        f'font-style="{style}" fill="{fill}">{s}</text>')


def station(x, y, kind="step", colour=INK):
    if kind == "step":
        add(f'<circle cx="{x}" cy="{y}" r="7" fill="#ffffff" stroke="{INK}" stroke-width="3"/>')
    elif kind == "optional":
        add(f'<circle cx="{x}" cy="{y}" r="7" fill="#ffffff" stroke="{INK}" stroke-width="2.5" stroke-dasharray="3 2.2"/>')
    elif kind == "planned":
        add(f'<circle cx="{x}" cy="{y}" r="7" fill="#ffffff" stroke="{PLANNED}" stroke-width="2.5" stroke-dasharray="3 2.2"/>')


def interchange(x, y0, y1, width=18):
    add(f'<rect x="{x - width / 2}" y="{y0 - 11}" width="{width}" height="{y1 - y0 + 22}" rx="9" '
        f'fill="#ffffff" stroke="{INK}" stroke-width="3"/>')


def line(d, colour, width=7, dash=None):
    extra = f' stroke-dasharray="{dash}"' if dash else ""
    add(f'<path d="{d}" fill="none" stroke="{colour}" stroke-width="{width}" stroke-linecap="round" '
        f'stroke-linejoin="round"{extra}/>')


add(f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" '
    f'font-family="{FONT}">')
add(f'<rect x="0" y="0" width="{W}" height="{H}" rx="18" fill="#ffffff"/>')
text(40, 52, "da-bar/chaincne", size=22, anchor="start", weight="bold")
text(40, 76, "Pairwise alignment of close genomes, chains, nets and liftOver chains", size=14, anchor="start", fill=MUTED)

# ---------------------------------------------------------------- aligner lines up to the PSL junction
for key, label, colour, y in LINES:
    bend = f"M {X_START} {y} H {X_CONV + 40} C {X_CONV + 95} {y} {X_JOIN - 55} {TRUNK_Y} {X_JOIN} {TRUNK_Y}"
    if key == "mummer":
        bend = f"M {X_START} {y} H {X_JOIN}"
    line(bend, colour)

# ---------------------------------------------------------------- trunk: chaining and netting, every pair
# The trunk leaves the PSL junction to the right and turns down; its stations are stacked, labels on the left.
X_T = 880
Y_SELF, Y_TILES, Y_CHAIN, Y_MERGE, Y_PRENET, Y_NET, Y_AXT, Y_END = 440, 495, 550, 605, 660, 715, 770, 840
line(f"M {X_JOIN} {TRUNK_Y} H {X_T - 40} C {X_T - 5} {TRUNK_Y} {X_T} {TRUNK_Y + 5} {X_T} {TRUNK_Y + 40} V {Y_END}", TRUNK, width=9)
# liftOver branch from the syntenic net, and the planned branch from the net alignments, both to the right
X_B1, X_B2, X_BEND = 1010, 1130, 1230
line(f"M {X_T} {Y_NET} H {X_BEND}", LIFT)
line(f"M {X_T} {Y_AXT} H {X_BEND - 30}", PLANNED, width=5, dash="9 7")
# ---------------------------------------------------------------- start and genome preparation
interchange(X_START, Y["last"], Y["input"], width=22)
text(X_START, Y["last"] - 44, "Samplesheet", size=13, weight="bold")
text(X_START, Y["last"] - 30, "genome pairs", size=11, fill=MUTED)
for key, label, colour, y in LINES:
    text(X_START + 22, y - 10, label, size=13, anchor="start", weight="bold", fill=colour)
interchange(X_PREP, Y["last"], Y["input"])
text(X_PREP, Y["last"] - 44, "faToTwoBit", size=12)
text(X_PREP, Y["last"] - 30, "twoBitInfo", size=12)
text(X_PREP, Y["input"] + 36, "2bit, sizes", size=11, fill=MUTED)
text(X_PREP, Y["input"] + 50, "(once per genome)", size=11, fill=MUTED)
# planned genome sheet beside the samplesheet
station(X_START + 60, Y["input"] + 88, "planned")
text(X_START + 74, Y["input"] + 92, "genome sheet: annotation, repeat masks (planned)", size=11, anchor="start",
     fill=PLANNED, style="italic")
line(f"M {X_START} {Y['input'] + 11} V {Y['input'] + 88} H {X_START + 53}", PLANNED, width=3, dash="5 4")

# ---------------------------------------------------------------- per-aligner stations
def label_above(x, y, s, size=13, fill=INK, style="normal"):
    text(x, y - 14, s, size=size, fill=fill, style=style)


def label_below(x, y, s, size=12, fill=MUTED, style="normal"):
    text(x, y + 23, s, size=size, fill=fill, style=style)


# LAST
station(330, Y["last"]); label_above(330, Y["last"], "lastdb -c")
station(400, Y["last"], "planned"); label_above(400, Y["last"], "last-train", fill=PLANNED, style="italic")
station(470, Y["last"]); label_above(470, Y["last"], "lastal"); label_below(470, Y["last"], "1 or N query chunks")
station(X_CONV, Y["last"]); label_above(X_CONV, Y["last"], "maf-convert psl"); label_below(X_CONV, Y["last"], "MAF, PSL, stats")
# LASTZ
station(400, Y["lastz"]); label_above(400, Y["lastz"], "lastz"); label_below(400, Y["lastz"], "per target chunk")
station(X_CONV, Y["lastz"]); label_above(X_CONV, Y["lastz"], "lavToPsl"); label_below(X_CONV, Y["lastz"], "PSL")
# MUMmer4
station(470, Y["mummer"]); label_above(470, Y["mummer"], "nucmer")
station(X_CONV, Y["mummer"]); label_above(X_CONV, Y["mummer"], "delta to PSL"); label_below(X_CONV, Y["mummer"], "delta, PSL")
# minimap2
station(470, Y["minimap2"]); label_above(470, Y["minimap2"], "minimap2"); label_below(470, Y["minimap2"], "-c --eqx, asm5/10/20")
station(X_CONV, Y["minimap2"]); label_above(X_CONV, Y["minimap2"], "PAF to PSL"); label_below(X_CONV, Y["minimap2"], "PAF, PSL")
# existing alignment
station(330, Y["input"]); label_above(330, Y["input"], "check names, lengths")
station(X_CONV, Y["input"], "optional"); label_above(X_CONV, Y["input"], "maf-convert psl"); label_below(X_CONV, Y["input"], "MAF input only")

# ---------------------------------------------------------------- PSL junction and trunk stations
add(f'<circle cx="{X_JOIN}" cy="{TRUNK_Y}" r="19" fill="#ffffff" stroke="{INK}" stroke-width="3.5"/>')
text(X_JOIN, TRUNK_Y + 4, "PSL", size=11, weight="bold")


def trunk_label(y, l1, l2="", fill=INK, style="normal", size=13):
    if l2:
        text(X_T - 20, y - 3, l1, size=size, anchor="end", fill=fill, style=style)
        text(X_T - 20, y + 13, l2, size=size - 1, anchor="end", fill=MUTED if fill == INK else fill, style=style)
    else:
        text(X_T - 20, y + 5, l1, size=size, anchor="end", fill=fill, style=style)


station(X_T, Y_SELF, "planned"); trunk_label(Y_SELF, "drop self diagonal", "(planned)", fill=PLANNED, style="italic")
station(X_T, Y_TILES, "optional"); trunk_label(Y_TILES, "split into tiles", "--chain_chunk_size")
station(X_T, Y_CHAIN); trunk_label(Y_CHAIN, "axtChain", "CNEr preset: near, medium, far")
station(X_T, Y_MERGE); trunk_label(Y_MERGE, "chainMergeSort")
station(X_T, Y_PRENET); trunk_label(Y_PRENET, "chainPreNet")
station(X_T, Y_NET); trunk_label(Y_NET, "chainNet, netSyntenic")
station(X_T, Y_AXT); trunk_label(Y_AXT, "netToAxt, axtSort")
add(f'<rect x="{X_T - 14}" y="{Y_END - 8}" width="28" height="16" rx="8" fill="{TRUNK}"/>')
text(X_T + 24, Y_END + 5, "chains, nets, net.axt", size=13, anchor="start", weight="bold")

# liftOver branch
station(X_B1, Y_NET); text(X_B1, Y_NET - 14, "netChainSubset", size=13)
station(X_B2, Y_NET); text(X_B2, Y_NET - 14, "chainStitchId", size=13)
add(f'<rect x="{X_BEND - 8}" y="{Y_NET - 14}" width="16" height="28" rx="8" fill="{LIFT}"/>')
text(X_BEND + 18, Y_NET + 5, "liftOver chains", size=13, anchor="start", weight="bold")

# planned branch
station(X_B1, Y_AXT, "planned"); text(X_B1, Y_AXT + 27, "reciprocal-best nets", size=13, fill=PLANNED, style="italic")
station(X_B2, Y_AXT, "planned"); text(X_B2 + 40, Y_AXT + 27, "CNE and GRB calling", size=13, fill=PLANNED, style="italic")

# ---------------------------------------------------------------- legend (lower left, below the aligner lines)
LX, LY0, DY = 60, 560, 34
items = [
    ("station", "step", "step"),
    ("station", "optional", "optional step"),
    ("station", "planned", "planned step"),
    ("line", (TRUNK, 9, None), "every pair: chaining and netting"),
    ("line", (LIFT, 7, None), "liftOver chains (--liftover, on by default)"),
    ("line", (PLANNED, 5, "9 7"), "planned"),
]
text(LX - 10, LY0 - 30, "Legend", size=13, anchor="start", weight="bold")
for i, (kind, spec, label) in enumerate(items):
    y = LY0 + i * DY
    if kind == "station":
        station(LX + 18, y, spec)
    else:
        colour, width, dash = spec
        line(f"M {LX} {y} H {LX + 36}", colour, width=width, dash=dash)
    planned = "planned" in label
    text(LX + 56, y + 5, label, size=13, anchor="start", fill=PLANNED if planned else INK, style="italic" if planned else "normal")
NY = LY0 + len(items) * DY + 22
text(LX - 10, NY, "Each pair is aligned with one aligner (samplesheet column aligner, or --aligner);", size=12, anchor="start", fill=MUTED)
text(LX - 10, NY + 17, "a pair with an existing alignment skips alignment. Every pair then goes", size=12, anchor="start", fill=MUTED)
text(LX - 10, NY + 34, "through the same chaining and netting.", size=12, anchor="start", fill=MUTED)

add("</svg>")
open(sys.argv[1], "w").write("\n".join(out) + "\n")
print("wrote", sys.argv[1])
