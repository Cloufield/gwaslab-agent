"""Compose the README demo GIF frames.

Scenes: tagline -> one request to a coding agent that installs GWASLab and runs a
whole study -> a mosaic of figures and capabilities -> why the results can be trusted
(roles and the self-update loop). Writes numbered PNG
frames to <work>/frames for gifski and ffmpeg. Called by build.sh.
"""

from __future__ import annotations

import argparse
import os

from PIL import Image, ImageChops, ImageDraw, ImageFilter, ImageFont

W, H = 960, 540
WHITE = (255, 255, 255)
NAVY = (15, 45, 74)
BLUE = (22, 119, 179)
LIGHT = (79, 195, 247)
PALE = (232, 244, 251)
GREY = (96, 116, 134)
LINE = (214, 226, 236)
BG = (244, 248, 251)
GREEN = (46, 160, 67)

# Animations play this much faster than the timings written below; each scene
# then holds its last frame for the reading time given in main().
SPEED = 2.0

SANS = "/System/Library/Fonts/HelveticaNeue.ttc"
HERO = "docs/assets/gwaslab-agent-hero.png"


_FONTS: dict = {}


def font(size: int, style: str = "regular") -> ImageFont.FreeTypeFont:
    key = (size, style)
    if key not in _FONTS:
        index = {"regular": 0, "bold": 1, "light": 7, "medium": 10}[style]
        try:
            _FONTS[key] = ImageFont.truetype(SANS, size, index=index)
        except OSError:
            _FONTS[key] = ImageFont.load_default(size)
    return _FONTS[key]


# ------------------------------------------------------------------ helpers


def ease_out(t: float) -> float:
    t = min(max(t, 0.0), 1.0)
    return 1 - (1 - t) ** 3


def ramp(t: float, start: float, dur: float = 0.45) -> float:
    return ease_out((t - start) / dur)


def mix(a, b, t: float):
    return tuple(round(x + (y - x) * t) for x, y in zip(a, b))


def fit(im: Image.Image, box_w: int, box_h: int) -> Image.Image:
    s = min(box_w / im.width, box_h / im.height)
    return im.resize(
        (max(1, round(im.width * s)), max(1, round(im.height * s))), Image.LANCZOS
    )


def load_rgb(path: str) -> Image.Image:
    im = Image.open(path)
    if im.mode in ("RGBA", "LA", "P"):
        im = im.convert("RGBA")
        bg = Image.new("RGB", im.size, WHITE)
        bg.paste(im, mask=im.split()[-1])
        return bg
    return im.convert("RGB")


def trim(im: Image.Image, pad: int = 6) -> Image.Image:
    bbox = ImageChops.difference(im, Image.new("RGB", im.size, WHITE)).getbbox()
    if not bbox:
        return im
    l, t, r, b = bbox
    return im.crop(
        (
            max(0, l - pad),
            max(0, t - pad),
            min(im.width, r + pad),
            min(im.height, b + pad),
        )
    )


def paste_alpha(
    base: Image.Image, overlay: Image.Image, xy, alpha: float = 1.0
) -> None:
    if alpha <= 0:
        return
    ov = overlay.convert("RGBA") if overlay.mode != "RGBA" else overlay
    if alpha < 1:
        ov = ov.copy()
        ov.putalpha(ov.split()[-1].point(lambda v: round(v * alpha)))
    base.paste(ov, (round(xy[0]), round(xy[1])), ov)


def layer(w: int, h: int) -> tuple[Image.Image, ImageDraw.ImageDraw]:
    im = Image.new("RGBA", (w, h), (0, 0, 0, 0))
    return im, ImageDraw.Draw(im)


def shadowed(im: Image.Image, radius: int = 12, blur: int = 10) -> Image.Image:
    """Add a soft drop shadow under an RGBA layer."""
    out = Image.new("RGBA", (im.width + 2 * blur, im.height + 2 * blur), (0, 0, 0, 0))
    mask = Image.new("L", out.size, 0)
    mask.paste(im.split()[-1].point(lambda v: 60 if v else 0), (blur, blur + 3))
    mask = mask.filter(ImageFilter.GaussianBlur(blur / 2))
    out.paste((10, 30, 50, 255), mask=mask)
    out.alpha_composite(im, (blur, blur))
    return out


def text_c(d: ImageDraw.ImageDraw, cx: float, y: float, text: str, fnt, fill) -> None:
    d.text((cx - d.textlength(text, font=fnt) / 2, y), text, font=fnt, fill=fill)


def header(im: Image.Image, t: float, title: str, sub: str, bg=WHITE) -> None:
    d = ImageDraw.Draw(im)
    a = ramp(t, 0.0, 0.4)
    text_c(d, W / 2, 22 - (1 - a) * 8, title, font(30, "bold"), mix(bg, NAVY, a))
    text_c(d, W / 2, 62, sub, font(17), mix(bg, GREY, ramp(t, 0.2, 0.4)))


def wrap(d: ImageDraw.ImageDraw, text: str, fnt, width: int) -> list[str]:
    lines, cur = [], ""
    for word in text.split():
        trial = f"{cur} {word}".strip()
        if d.textlength(trial, font=fnt) <= width or not cur:
            cur = trial
        else:
            lines.append(cur)
            cur = word
    if cur:
        lines.append(cur)
    return lines


def person_icon(size: int, color=NAVY) -> Image.Image:
    im, d = layer(size, size)
    d.ellipse((0, 0, size - 1, size - 1), fill=PALE + (255,))
    r = size * 0.17
    cx = size / 2
    d.ellipse((cx - r, size * 0.2, cx + r, size * 0.2 + 2 * r), fill=color)
    d.pieslice((size * 0.2, size * 0.58, size * 0.8, size * 1.18), 180, 360, fill=color)
    mask = Image.new("L", (size, size), 0)
    ImageDraw.Draw(mask).ellipse((0, 0, size - 1, size - 1), fill=255)
    im.putalpha(ImageChops.multiply(im.split()[-1], mask))
    return im


def robot_icon(root: str, size: int) -> Image.Image:
    hero = load_rgb(os.path.join(root, HERO))
    head = trim(hero.crop((250, 15, 460, 205)), pad=4)
    head = fit(head, int(size * 0.78), int(size * 0.78))
    im, d = layer(size, size)
    d.ellipse((0, 0, size - 1, size - 1), fill=PALE + (255,))
    im.paste(head, ((size - head.width) // 2, (size - head.height) // 2))
    mask = Image.new("L", (size, size), 0)
    ImageDraw.Draw(mask).ellipse((0, 0, size - 1, size - 1), fill=255)
    im.putalpha(mask)
    return im


def check(d: ImageDraw.ImageDraw, x: float, y: float, s: int, color=GREEN) -> None:
    d.ellipse((x, y, x + s, y + s), fill=color)
    d.line(
        [
            (x + s * 0.27, y + s * 0.52),
            (x + s * 0.44, y + s * 0.7),
            (x + s * 0.75, y + s * 0.32),
        ],
        fill=WHITE,
        width=max(2, s // 7),
    )


# ------------------------------------------------------------------- scenes


TAGLINE = ("Let agents write the code. ", "You think about the science.")


def scene_title(root: str, fps: int, secs: float = 1.8):
    """Complete from the first frame, so a still of frame 1 says what GWASLab is."""
    hero = fit(load_rgb(os.path.join(root, HERO)), 900, 380)
    f_tag = font(32, "bold")
    im = Image.new("RGB", (W, H), WHITE)
    paste_alpha(im, hero, ((W - hero.width) / 2, 8))
    d = ImageDraw.Draw(im)
    first, second = TAGLINE
    w1, w2 = d.textlength(first, font=f_tag), d.textlength(second, font=f_tag)
    x = (W - w1 - w2) / 2
    d.text((x, 402), first, font=f_tag, fill=NAVY)
    d.text((x + w1, 402), second, font=f_tag, fill=BLUE)
    text_c(
        d,
        W / 2,
        456,
        "GWAS summary statistics: QC, harmonization, analysis and figures",
        font(18),
        GREY,
    )
    text_c(d, W / 2, 488, "cloufield.github.io/gwaslab-agent", font(17, "medium"), BLUE)
    return [im.copy() for _ in range(round(secs * fps / SPEED))]


TRUST_ROLES = [
    (
        "Maintainer",
        "decides how correctness is judged",
        NAVY,
        [
            "Chooses the references and tolerances",
            "Approves every change to a calculated result",
        ],
    ),
    (
        "Coding agents",
        "handle the volume",
        BLUE,
        [
            "Write the code and tests, run the checks",
            "Operate GWASLab through the CLI and skill",
        ],
    ),
]

SELF_UPDATE = [
    "An agent changes the code",
    "The six-layer architecture checks its structure",
    "Tests compare with independent results",
    "The maintainer approves result changes",
]


def compact_role(
    icon: Image.Image, title: str, sub: str, accent, items: list[str], w: int, h: int
) -> Image.Image:
    im, d = layer(w, h)
    d.rounded_rectangle(
        (0, 0, w - 1, h - 1), 12, fill=WHITE + (255,), outline=LINE + (255,)
    )
    d.rounded_rectangle((0, 0, w - 1, 58), 12, fill=accent + (255,))
    d.rectangle((0, 44, w - 1, 58), fill=accent + (255,))
    im.alpha_composite(icon, (12, 9))
    d.text((64, 8), title, font=font(20, "bold"), fill=WHITE)
    d.text((64, 33), sub, font=font(14), fill=mix(accent, WHITE, 0.85))
    for k, item in enumerate(items):
        y = 74 + k * 28
        d.ellipse((20, y + 6, 28, y + 14), fill=accent + (255,))
        d.text((40, y), item, font=font(16), fill=NAVY)
    return im


def scene_trust(root: str, fps: int, secs: float = 6.4):
    icons = [person_icon(40), robot_icon(root, 40)]
    cards = [
        shadowed(
            compact_role(icons[k], *TRUST_ROLES[k][:3], TRUST_ROLES[k][3], 430, 140),
            blur=8,
        )
        for k in range(2)
    ]
    f_chip = font(15, "medium")
    cx0, cx1, ch, cgap, cy0 = 510, 900, 40, 16, 128
    frames = []
    for i in range(round(secs * fps / SPEED)):
        t = i / fps * SPEED
        im = Image.new("RGB", (W, H), BG)
        header(
            im,
            t,
            "Why the results can be trusted",
            "built by a maintainer and coding agents, each with a clear role",
            BG,
        )
        for k, card in enumerate(cards):
            a = ramp(t, 0.3 + 0.6 * k, 0.45)
            paste_alpha(im, card, (40 - 8 + (1 - a) * -24, 104 + k * 152 - 8), a)
        d = ImageDraw.Draw(im)
        la = ramp(t, 1.5, 0.4)
        if la > 0:
            d.text(
                (cx0, 104),
                "SELF-UPDATE LOOP",
                font=font(12, "bold"),
                fill=mix(BG, BLUE, la),
            )
        for k, chip in enumerate(SELF_UPDATE):
            a = ramp(t, 1.7 + 0.45 * k, 0.35)
            if a <= 0:
                break
            y = cy0 + k * (ch + cgap)
            d.rounded_rectangle(
                (cx0, y, cx1, y + ch), 20, fill=mix(BG, NAVY if k == 3 else BLUE, a)
            )
            d.text((cx0 + 18, y + 11), chip, font=f_chip, fill=mix(BG, WHITE, a))
            if k < len(SELF_UPDATE) - 1:
                ax = cx0 + 40
                d.line(
                    [(ax, y + ch + 2), (ax, y + ch + cgap - 5)],
                    fill=mix(BG, GREY, a),
                    width=2,
                )
                d.polygon(
                    [
                        (ax - 5, y + ch + cgap - 7),
                        (ax + 5, y + ch + cgap - 7),
                        (ax, y + ch + cgap - 1),
                    ],
                    fill=mix(BG, GREY, a),
                )
        # Back arrow from the last step to the first: the loop.
        ra = ramp(t, 3.6, 0.4)
        if ra > 0:
            col = mix(BG, GREY, ra)
            y_first, y_last = cy0 + ch / 2, cy0 + 3 * (ch + cgap) + ch / 2
            rx = cx1 + 18
            d.line(
                [(cx1 + 2, y_last), (rx, y_last), (rx, y_first), (cx1 + 10, y_first)],
                fill=col,
                width=2,
            )
            d.polygon(
                [(cx1 + 12, y_first - 5), (cx1 + 12, y_first + 5), (cx1 + 3, y_first)],
                fill=col,
            )
        d.text(
            (cx0, 356),
            "Every step is recorded, so any result can be replayed",
            font=font(15),
            fill=mix(BG, GREY, ramp(t, 3.9, 0.4)),
        )
        b = ramp(t, 4.3, 0.45)
        if b > 0:
            d.rounded_rectangle((40, 424, W - 40, 512), 14, fill=mix(BG, WHITE, b))
            text_c(
                d,
                W / 2,
                440,
                "Every calculation is compared with an independent result:",
                font(18, "medium"),
                mix(WHITE, NAVY, b),
            )
            text_c(
                d,
                W / 2,
                470,
                "the original tool on the same data (LDSC, SMR, MR-MEGA, TwoSampleMR…) or a value derived by hand",
                font(16),
                mix(WHITE, GREY, b),
            )
        frames.append(im)
    return frames


V, T, F, P = (
    "docs/images/viz/",
    "docs/images/tutorial/",
    "docs/images/workflows/",
    "docs/phenotype/example/",
)
WALL_ROWS = [
    # Genome-wide views (the mosaic interleaves the three groups).
    [
        V + "manhattan_anno.png",
        V + "miami.png",
        V + "complex_stacked_genome.png",
        V + "phenogram_anno.png",
        V + "qq_stratified.png",
        V + "snp_density.png",
        V + "gwheatmap.png",
        V + "stacked_genome_qq.png",
        F + "non-human-arabidopsis-manhattan-qq.png",
        V + "bbj_three_traits_stacked.png",
        V + "lead_overlap.png",
        V + "sankey_three.png",
    ],
    # Loci, LD and fine-mapping.
    [
        V + "region_ld.png",
        V + "ld_block.png",
        V + "complex_chromatin.png",
        V + "complex_finemap.png",
        T + "finemap_panels.png",
        V + "stacked_region_two_refs.png",
        V + "ld_links.png",
        V + "arc.png",
        V + "track.png",
        V + "complex_alphagenome.png",
        F + "non-human-chicken-region.png",
        T + "susie_diagnostic.png",
    ],
    # Cross-trait, PRS and phenotypes.
    [
        V + "compare_effect.png",
        F + "end-to-end-meta-forest.png",
        F + "end-to-end-mr-scatter-funnel.png",
        V + "rg_values.png",
        F + "end-to-end-gsem-rg.png",
        V + "trumpet.png",
        V + "power.png",
        V + "prs_roc.png",
        V + "prs_quantiles.png",
        V + "effect_multi.png",
        P + "ancestry.png",
        P + "sbp_normalization.png",
        F + "end-to-end-cis-trans.png",
        V + "daf.png",
    ],
]

CAPABILITIES = [
    "QC",
    "Harmonization",
    "Liftover",
    "rsID assignment",
    "Known-locus checks",
    "Clumping",
    "COJO",
    "ABF",
    "SuSiE",
    "LDSC h\u00b2",
    "Genetic correlation",
    "Meta-analysis",
    "Colocalization",
    "Mendelian randomization",
    "SMR / HEIDI",
    "MTAG",
    "CC-GWAS",
    "Genomic SEM",
    "MAGMA",
    "scDRS",
    "Polygenic scores",
    "Phenotype QC",
]


def catalog_counts() -> tuple[int, int, int]:
    """Operations, plot types and named sumstats formats, from the installed catalog.

    Falls back to the counts of GWASLab 5.0.1 when gwaslab-agent is not installed.
    """
    try:
        import _gwaslab_agent_catalog as catalog
    except ImportError:
        return 168, 32, 51
    ops = catalog.list_ops()
    n_plot = sum(1 for o in ops if o["id"].startswith("viz.plot_"))
    n_fmt = sum(1 for f in catalog.list_formats() if not f.startswith("auto"))
    return len(ops), n_plot, n_fmt


def justified_rows(
    images: list[Image.Image], width: int, target_h: int, n_rows: int, gap: int
):
    """Pack images into rows that each fill `width` exactly (a justified mosaic)."""
    rows, row, i = [], [], 0
    while len(rows) < n_rows and i < len(images):
        row.append(images[i])
        i += 1
        natural = sum(im.width * target_h / im.height for im in row) + gap * (
            len(row) - 1
        )
        if natural >= width:
            rows.append(row)
            row = []
    out = []
    for row in rows:
        inner = width - gap * (len(row) - 1)
        h = inner / sum(im.width / im.height for im in row)
        out.append((row, h))
    return out


def scene_wall(root: str, fps: int, secs: float = 6.0):
    import random

    # Interleave the three themes so every row mixes genome-wide, locus and cross-trait plots.
    pool = [rel for group in zip(*WALL_ROWS) for rel in group]
    pool += [rel for row in WALL_ROWS for rel in row[min(map(len, WALL_ROWS)) :]]
    images = [trim(load_rgb(os.path.join(root, rel)), pad=10) for rel in pool]
    left, top, gap, width = 30, 96, 8, W - 60
    tiles = []
    y = top
    for row, h in justified_rows(images, width, 100, 4, gap):
        x = left
        for img in row:
            w = img.width * h / img.height
            tile, d = layer(round(w), round(h))
            d.rounded_rectangle(
                (0, 0, tile.width - 1, tile.height - 1),
                6,
                fill=WHITE + (255,),
                outline=LINE + (255,),
            )
            inner = fit(img, tile.width - 8, tile.height - 8)
            tile.paste(
                inner,
                ((tile.width - inner.width) // 2, (tile.height - inner.height) // 2),
            )
            tiles.append((tile, x, y))
            x += w + gap
        y += h + gap
    order = list(range(len(tiles)))
    random.Random(7).shuffle(order)
    appear = {k: 0.3 + 2.6 * j / len(tiles) for j, k in enumerate(order)}
    # Capability ribbon, drawn twice end to end so it can scroll without a gap.
    f_chip = font(15, "medium")
    probe = ImageDraw.Draw(Image.new("RGB", (1, 1)))
    widths = [probe.textlength(c, font=f_chip) + 24 for c in CAPABILITIES]
    rib_w = int(sum(widths) + 10 * len(widths))
    ribbon, d = layer(rib_w * 2, 34)
    x = 0
    for _ in range(2):
        for c, w in zip(CAPABILITIES, widths):
            d.rounded_rectangle((x, 0, x + w, 33), 17, fill=NAVY + (255,))
            d.text((x + 12, 8), c, font=f_chip, fill=WHITE)
            x += w + 10
    n_ops, n_plot, n_fmt = catalog_counts()
    sub = f"{n_ops} operations  \u00b7  {n_plot} plot types  \u00b7  {n_fmt} sumstats formats  \u00b7  human and non-human"
    frames = []
    for i in range(round(secs * fps / SPEED)):
        t = i / fps * SPEED
        real = (
            (i // 2) * 2 / fps
        )  # the ribbon moves every other frame, to keep the GIF small
        im = Image.new("RGB", (W, H), BG)
        header(im, t, "Everything in one toolkit", sub, BG)
        for k, (tile, x, y) in enumerate(tiles):
            a = ramp(t, appear[k], 0.3)
            if a <= 0:
                continue
            if a < 1:
                s_ = 0.85 + 0.15 * a
                small = tile.resize(
                    (max(1, round(tile.width * s_)), max(1, round(tile.height * s_))),
                    Image.BILINEAR,
                )
                paste_alpha(
                    im,
                    small,
                    (
                        x + (tile.width - small.width) / 2,
                        y + (tile.height - small.height) / 2,
                    ),
                    a,
                )
            else:
                paste_alpha(im, tile, (x, y))
        rx = -((60 * real) % rib_w)
        paste_alpha(im, ribbon, (rx, 496), ramp(t, 0.5, 0.4))
        frames.append(im)
    return frames


WF = "docs/images/workflows/end-to-end-"
TYPE_CPS = 45  # characters per second for the typed request


# One request, the whole study: installing GWASLab, then the steps of
# examples/workflows/end_to_end.py in its full mode (docs/examples/end-to-end.md), which
# writes results/, figures/ and run.json.
ONE_SHOT_ASK = "Install GWASLab, run the full T2D analysis and send me the results."
ONE_SHOT_STEPS = [
    "Install gwaslab-agent and the skill",
    "Infer genome build and ancestry",
    "QC and filtering",
    "Lead variants and nearest genes",
    "Check loci against GWAS Catalog",
    "Harmonize to the reference genome",
    "ABF and SuSiE fine-mapping",
    "COJO conditional analysis",
    "Classify cis and trans pairs",
    "LDSC heritability",
    "Lift over to GRCh38",
    "Meta-analysis with KoGES",
    "Genetic correlation",
    "Clump instruments, two-sample MR",
    "Colocalization at PAX4",
    "Genomic SEM and polygenic scores",
    "Export GWAS-SSF and validate",
    "Replay the pipeline, match checksums",
]
# Headline numbers from the same workflow page: lead variants, observed-scale LDSC h2,
# rg with KoGES BMI, IVW estimate for KoGES BMI on BBJ T2D, ABF PP(H4) with BBJ BMI.
ONE_SHOT_RESULTS = "75 loci  \u00b7  SNP h\u00b2 0.10  \u00b7  rg with BMI 0.41  \u00b7  MR (IVW) 0.78  \u00b7  colocalization PP(H4) 0.998"
ONE_SHOT_FIGS = [
    WF + "manhattan-qq.png",
    WF + "regional-ld.png",
    WF + "meta-forest.png",
    WF + "mr-scatter-funnel.png",
    WF + "gsem-rg.png",
    WF + "prs-roc.png",
]


def scene_one_shot(root: str, fps: int, secs: float = 8.4):
    icons = {"user": person_icon(40), "agent": robot_icon(root, 40)}
    thumbs = []
    for rel in ONE_SHOT_FIGS:
        img = fit(trim(load_rgb(os.path.join(root, rel))), 112, 60)
        tile, d = layer(120, 68)
        d.rounded_rectangle(
            (0, 0, 119, 67), 6, fill=WHITE + (255,), outline=LINE + (255,)
        )
        tile.paste(img, ((120 - img.width) // 2, (68 - img.height) // 2))
        thumbs.append(tile)
    f, f_step = font(17), font(15)
    t_type0 = 0.3
    t_steps0 = t_type0 + len(ONE_SHOT_ASK) / TYPE_CPS + 0.3
    step_dt = 0.2
    t_figs0 = t_steps0 + len(ONE_SHOT_STEPS) * step_dt + 0.1
    t_done = t_figs0 + len(thumbs) * 0.14 + 0.3
    cx0, cy0, cx1, cy1 = 120, 158, 900, 528  # agent card
    frames = []
    for i in range(round(secs * fps / SPEED)):
        t = i / fps * SPEED
        im = Image.new("RGB", (W, H), WHITE)
        header(
            im,
            t,
            "Just ask your agent",
            "one sentence in, a finished and replayable study out: no commands to copy",
        )
        d = ImageDraw.Draw(im)
        # The request.
        n = min(len(ONE_SHOT_ASK), int(max(0.0, t - t_type0) * TYPE_CPS) + 1)
        bw = d.textlength(ONE_SHOT_ASK, font=f) + 32
        x1 = cx1 - 46
        d.rounded_rectangle((x1 - bw, 104, x1, 148), 18, fill=BLUE)
        d.text((x1 - bw + 16, 115), ONE_SHOT_ASK[:n], font=f, fill=WHITE)
        im.paste(icons["user"].convert("RGB"), (cx1 - 40, 106), icons["user"])
        if t < t_steps0 - 0.15:
            frames.append(im)
            continue
        # The agent's card: steps tick off in two columns, a progress bar follows.
        im.paste(icons["agent"].convert("RGB"), (cx0 - 52, cy0 + 2), icons["agent"])
        d.rounded_rectangle((cx0, cy0, cx1, cy1), 18, fill=BG, outline=LINE)
        done = max(0, min(len(ONE_SHOT_STEPS), int((t - t_steps0) / step_dt) + 1))
        half = (len(ONE_SHOT_STEPS) + 1) // 2
        for k, step in enumerate(ONE_SHOT_STEPS):
            col, row = divmod(k, half)
            x, y = cx0 + 22 + col * 390, cy0 + 14 + row * 22
            if k < done:
                check(d, x, y + 2, 16)
                d.text((x + 26, y), step, font=f_step, fill=NAVY)
            else:
                d.ellipse((x, y + 2, x + 16, y + 18), outline=LINE, width=2)
                d.text((x + 26, y), step, font=f_step, fill=mix(BG, GREY, 0.45))
        by = cy0 + 14 + half * 22 + 4
        frac = done / len(ONE_SHOT_STEPS)
        d.rounded_rectangle((cx0 + 22, by, cx1 - 22, by + 8), 4, fill=LINE)
        if frac > 0:
            d.rounded_rectangle(
                (cx0 + 22, by, cx0 + 22 + (cx1 - cx0 - 44) * frac, by + 8),
                4,
                fill=GREEN if frac >= 1 else BLUE,
            )
        # The figures arrive, then the summary line.
        for k, tile in enumerate(thumbs):
            a = ramp(t, t_figs0 + 0.14 * k, 0.25)
            x = cx0 + 22 + k * ((cx1 - cx0 - 44 - 120) / (len(thumbs) - 1))
            paste_alpha(im, tile, (x, by + 18 + (1 - a) * 12), a)
        a = ramp(t, t_done, 0.35)
        if a > 0:
            d.text(
                (cx0 + 22, by + 94),
                ONE_SHOT_RESULTS,
                font=font(17, "bold"),
                fill=mix(BG, BLUE, a),
            )
        a = ramp(t, t_done + 0.4, 0.35)
        if a > 0:
            d.text(
                (cx0 + 22, by + 122),
                f"Done: {len(ONE_SHOT_STEPS)} steps, with results/, figures/ and run.json to replay every one",
                font=font(15),
                fill=mix(BG, GREY, a),
            )
        frames.append(im)
    return frames


# ------------------------------------------------------------------- output


class Sequence:
    """Writes frames, cross-fading each scene into the next."""

    def __init__(self, out_dir: str, xfade: int):
        self.out_dir, self.xfade, self.n = out_dir, xfade, 0
        self.tail: list[Image.Image] = []
        os.makedirs(out_dir, exist_ok=True)

    def _write(self, im: Image.Image) -> None:
        self.n += 1
        im.save(os.path.join(self.out_dir, f"{self.n:05d}.png"))

    def add(self, frames: list[Image.Image], hold: int = 0) -> None:
        frames = frames + [frames[-1]] * hold
        k = min(self.xfade, len(self.tail), len(frames))
        for prev in self.tail[: len(self.tail) - k]:
            self._write(prev)
        for j in range(k):
            frames[j] = Image.blend(
                self.tail[len(self.tail) - k + j], frames[j], (j + 1) / (k + 1)
            )
        hold = min(self.xfade, len(frames))
        for im in frames[: len(frames) - hold]:
            self._write(im)
        self.tail = frames[len(frames) - hold :]

    def close(self) -> None:
        for im in self.tail:
            self._write(im)
        self.tail = []


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", required=True)
    ap.add_argument("--work", required=True)
    ap.add_argument("--fps", type=int, default=15)
    args = ap.parse_args()
    fps = args.fps
    seq = Sequence(os.path.join(args.work, "frames"), xfade=max(1, round(0.3 * fps)))
    sec = lambda s: round(s * fps)  # noqa: E731
    seq.add(scene_title(args.root, fps), hold=sec(1.2))
    seq.add(scene_one_shot(args.root, fps), hold=sec(2.0))
    seq.add(scene_wall(args.root, fps))
    seq.add(scene_trust(args.root, fps), hold=sec(1.8))
    seq.close()
    print(f"{seq.n} frames, {seq.n / fps:.1f} s at {fps} fps")  # noqa: T201


if __name__ == "__main__":
    main()
