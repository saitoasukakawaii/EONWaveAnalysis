"""Font selection and reproducible Matplotlib output for validation plots."""
from matplotlib.font_manager import get_font_names


def chinese_font():
    installed = set(get_font_names())
    for family in ("Microsoft YaHei", "Noto Sans CJK SC", "PingFang SC", "SimHei", "Heiti SC",
                   "Source Han Sans SC", "WenQuanYi Zen Hei", "Arial Unicode MS"):
        if family in installed:
            return family
    raise RuntimeError("A Chinese font is required for the validation plots, e.g. Noto Sans CJK SC")


def save_plot(fig, dest, dpi):
    if dest.suffix.lower() != ".svg":
        fig.savefig(dest, dpi=dpi)
        return
    fig.savefig(dest, dpi=dpi, metadata={"Date": None})
    # Matplotlib emits multi-line paths with spaces immediately before
    # newlines. Keep the newline separator and avoid whitespace-only diffs.
    text = dest.read_text(encoding="utf-8")
    dest.write_text("".join(line.rstrip()+"\n" for line in text.splitlines()), encoding="utf-8", newline="\n")
