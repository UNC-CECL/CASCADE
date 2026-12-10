"""
Flicker between finished figures as a looping GIF, to see what changed between runs.

    python scripts/real-world-cases/Hatteras/figure_making/tools/flicker_gif.py A.png B.png --out compare/a_vs_b.gif
    python .../flicker_gif.py A.png B.png C.png --labels "fab_manual" "fab_crest_manual" "lidar" --ms 1000
    python .../flicker_gif.py --dirs <run A figures> <run B figures> --out <folder>

Any number of PNGs, shown in the order given. Frames of different pixel sizes are padded with white to the
largest (top-left aligned), so a few pixels' difference from bbox_inches="tight" does not stop it; the flicker
only reads well when the figures share axes limits and colour scales. --labels writes each frame's name in its
top-left corner. All frames share one colour palette, so what did not change does not flicker; two identical
figures in a row are refused.

--dirs: the paths are folders (e.g. two runs' figure folders). Every PNG found in all of them under the same
name and subfolder becomes one GIF, labelled with the folder names, written under --out with the same
subfolders (default: <first folder's parent>/<A>_vs_<B>/). Figures identical in every folder are skipped and
listed; so are figures only one folder has.

Single figures: without --out, writes <first figure's folder>/<stem1>_vs_<stem2>.gif.

Based on create_gifs.py by Lexi (Van Blunk) Fiegelist, 2026-12-07 (imageio mimwrite of a list of PNGs).

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-12-09
"""

from __future__ import annotations

import argparse
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont


# One figure as an RGB frame, transparency flattened onto white
def load_frame(path: Path) -> Image.Image:
    im = Image.open(path)
    if im.mode in ("RGBA", "LA", "P"):
        im = im.convert("RGBA")
        bg = Image.new("RGB", im.size, "white")
        bg.paste(im, mask=im.getchannel("A"))
        return bg
    return im.convert("RGB")


# Pad every frame with white to the largest width and height
def pad_to_common(frames: list[Image.Image]) -> list[Image.Image]:
    w = max(f.width for f in frames)
    h = max(f.height for f in frames)
    out = []
    for f in frames:
        canvas = Image.new("RGB", (w, h), "white")
        canvas.paste(f, (0, 0))
        out.append(canvas)
    return out


# Map every frame onto one shared 256-colour palette, so a colour both figures share is drawn the same in both
# (Pillow otherwise builds a palette per frame, and unchanged areas can shift colour and flicker too)
def shared_palette(frames: list[Image.Image]) -> list[Image.Image]:
    w, h = frames[0].size
    sheet = Image.new("RGB", (w, h * len(frames)))
    for i, f in enumerate(frames):
        sheet.paste(f, (0, i * h))
    pal = sheet.quantize(colors=256, method=Image.Quantize.MEDIANCUT)
    return [f.quantize(palette=pal, dither=Image.Dither.NONE) for f in frames]


# Write a label in the top-left corner on a white box
def stamp(frame: Image.Image, text: str) -> None:
    size = max(14, frame.height // 30)
    try:
        font = ImageFont.load_default(size=size)
    except TypeError:  # Pillow < 10.1 has one fixed-size default font
        font = ImageFont.load_default()
    draw = ImageDraw.Draw(frame)
    x0, y0, x1, y1 = draw.textbbox((10, 10), text, font=font)
    draw.rectangle((x0 - 6, y0 - 4, x1 + 6, y1 + 4), fill="white", outline="black")
    draw.text((10, 10), text, fill="black", font=font)


# One GIF from one list of figures. Returns None when written, else why not (identical figures).
def make_gif(paths: list[Path], out: Path, labels: list[str] | None, ms: int) -> str | None:
    frames = [load_frame(p) for p in paths]
    for i in range(1, len(frames)):
        if frames[i].size == frames[i - 1].size and frames[i].tobytes() == frames[i - 1].tobytes():
            return f"{paths[i - 1]} and {paths[i]} are identical, pixel for pixel: nothing would flicker"
    sizes = {f.size for f in frames}
    frames = pad_to_common(frames)
    if labels:
        for f, text in zip(frames, labels):
            stamp(f, text)
    frames = shared_palette(frames)

    out.parent.mkdir(parents=True, exist_ok=True)
    frames[0].save(out, save_all=True, append_images=frames[1:], duration=ms, loop=0, optimize=False)
    print(f"  {len(frames)} frames, {ms} ms each -> {out}")
    if len(sizes) > 1:
        print(f"    note: the figures differ in size {sorted(sizes)}; padded with white to "
              f"{frames[0].size}, so check the axes line up.")
    return None


# Folder mode: one GIF per PNG found, by the same path, in every folder
def folder_mode(dirs: list[Path], out_dir: Path | None, labels: list[str] | None, ms: int) -> None:
    found = [{p.relative_to(d) for p in d.rglob("*.png")} for d in dirs]
    common = sorted(set.intersection(*found))
    if not common:
        raise SystemExit("No PNG has the same name (and subfolder) in every folder.")
    labels = labels or [d.name for d in dirs]
    out_dir = out_dir or dirs[0].parent / "_vs_".join(d.name for d in dirs)

    skipped = []
    for rel in common:
        why = make_gif([d / rel for d in dirs], (out_dir / rel).with_suffix(".gif"), labels, ms)
        if why:
            skipped.append(rel)
    print(f"\n  {len(common) - len(skipped)} GIFs in {out_dir}")
    if skipped:
        print(f"  {len(skipped)} skipped, the figure is identical in every folder:")
        for rel in skipped:
            print(f"    {rel.as_posix()}")
    for d, names in zip(dirs, found):
        only = sorted(names - set(common))
        if only:
            print(f"  {len(only)} only in {d}, not compared:")
            for rel in only:
                print(f"    {rel.as_posix()}")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0].strip())
    ap.add_argument("paths", nargs="+", type=Path, help="PNGs in the order shown, or with --dirs, folders")
    ap.add_argument("--dirs", action="store_true",
                    help="the paths are run folders: one GIF per PNG they share by name and subfolder")
    ap.add_argument("--out", type=Path, help="GIF to write, or with --dirs the folder for the GIFs")
    ap.add_argument("--labels", nargs="+", help="one label per figure or folder, drawn top-left "
                                                "(with --dirs, default: the folder names)")
    ap.add_argument("--ms", type=int, default=1000, help="milliseconds per frame (default 1000)")
    args = ap.parse_args()

    if len(args.paths) < 2:
        raise SystemExit("Give at least two figures or folders.")
    missing = [p for p in args.paths if not p.exists()]
    if missing:
        raise SystemExit("Not found:\n  " + "\n  ".join(str(p) for p in missing))
    if args.labels and len(args.labels) != len(args.paths):
        raise SystemExit(f"{len(args.labels)} labels for {len(args.paths)} paths.")

    if args.dirs:
        not_dirs = [p for p in args.paths if not p.is_dir()]
        if not_dirs:
            raise SystemExit("--dirs needs folders; not a folder:\n  " + "\n  ".join(map(str, not_dirs)))
        folder_mode(args.paths, args.out, args.labels, args.ms)
        return

    out = args.out or args.paths[0].parent / f"{args.paths[0].stem}_vs_{args.paths[1].stem}.gif"
    why = make_gif(args.paths, out, args.labels, args.ms)
    if why:
        raise SystemExit(why + ".")


if __name__ == "__main__":
    main()
