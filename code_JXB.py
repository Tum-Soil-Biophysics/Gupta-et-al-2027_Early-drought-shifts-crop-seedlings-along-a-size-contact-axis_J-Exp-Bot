import os, warnings, itertools
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.lines as mlines
import matplotlib.patches as mpatches
import matplotlib.ticker as mticker

from scipy import stats
import statsmodels.formula.api as smf
from statsmodels.stats.diagnostic import het_breuschpagan
from patsy import build_design_matrices
from scipy.linalg import cho_factor, cho_solve
from scipy.optimize import minimize

warnings.filterwarnings("ignore")

# =============================================================================
# Input and output folder
#   The script uses the folder it is saved in: keep this .py file and
#   Data.xlsx in the same folder and run it from anywhere.
#   All figures and tables are written into that same folder.
try:
    DATA_DIR = os.path.dirname(os.path.abspath(__file__))
except NameError:                      # e.g. code pasted into an interactive console
    DATA_DIR = os.getcwd()
INPUT_FILE = os.path.join(DATA_DIR, "Data.xlsx")
OUTPUT_DIR = DATA_DIR
# =============================================================================
# Supplementary tables: only the tables used in the manuscript are produced.
# All of them are written together as ONE editable Word file (Supplementary_Tables.docx)
# and ONE Excel file (Supplementary_Tables.xlsx).
# Order below = order in the Word/Excel file.
KEEP_TABLES = [
    "Table_SampleSizes_PerGenotype",          # Table S2: sample sizes
    "Table_Global_ANOVA",                     # Table S4: global mixed model
    "Table_SoilSpecies_Drought_ANOVA",        # Table S7: soil x species under drought
    "Table_DroughtContrasts_CI",              # Table S6: drought contrasts, 95% CI
    "Table_SoilContrasts_Drought_CI",         # Table S8: soil contrasts under drought, 95% CI
    "Table_CultivarComparison",               # Table S9: pairwise species contrasts (Holm)
    "Table_LegumesVsMaize_DroughtEffect",     # Table S5: planned legumes vs maize contrasts
    "Table_PCA_Loadings",                     # Table S3: PCA loadings, pooled vs equal species weight
    "Table_FigS3_Regressions",                # Table S10: Fig. S3 regressions
    "Table_FoldChanges_Nitrogen_Drought",     # Table S11: rhizosheath N
]
SUPP_TABLES = {}


def _register_table(name, df, title, footnote=None):
    """Keep a table (as displayed) for the combined editable Word/Excel output."""
    if name in KEEP_TABLES:
        SUPP_TABLES[name] = (df.copy(), title, footnote)


TABLE_NUMBERS = {   # supplementary table numbers = order of first citation in the text
    "Table_SampleSizes_PerGenotype": "S2", "Table_PCA_Loadings": "S3",
    "Table_Global_ANOVA": "S4", "Table_LegumesVsMaize_DroughtEffect": "S5",
    "Table_DroughtContrasts_CI": "S6", "Table_SoilSpecies_Drought_ANOVA": "S7",
    "Table_SoilContrasts_Drought_CI": "S8", "Table_CultivarComparison": "S9",
    "Table_FigS3_Regressions": "S10", "Table_FoldChanges_Nitrogen_Drought": "S11"}
TABLE_TITLES = {    # titles in manuscript wording
    "Table_Global_ANOVA": "Linear mixed model for all traits: water regime × soil × species (fixed) with genotype nested within species (random)",
    "Table_SoilSpecies_Drought_ANOVA": "Effects of soil and species under drought (from the global mixed model)",
    "Table_DroughtContrasts_CI": "Drought vs well-watered contrasts within each species × soil combination (95% CI)",
    "Table_SoilContrasts_Drought_CI": "Silt loam vs sandy loam under drought within each species (95% CI)",
    "Table_CultivarComparison": "Pairwise species comparisons under drought within each soil (Holm-adjusted)",
    "Table_LegumesVsMaize_DroughtEffect": "Planned contrasts of legumes vs maize: drought effect and level under drought (95% CI)",
    "Table_FoldChanges_Nitrogen_Drought": "Rhizosheath N: drought vs well watered within each species × soil combination",
}
_WORDING = [("Treat×Soil×Species", "Water regime × Soil × Species"), ("Treat×Soil", "Water regime × Soil"),
            ("Treat×Species", "Water regime × Species"), ("G×Treat", "G × Water regime"),
            ("Origin×Treat×Soil", "Origin × Water regime × Soil"), ("Origin×Treat", "Origin × Water regime"),
            ("Treatment", "Water regime"), ("Optimum", "Well watered"), ("_Opt", " well watered"),
            ("_Drt", " drought"), ("Drt/Opt", "Drought/Well watered"), ("Drt-Opt", "Drought − Well watered"),
            ("Cultivar", "Species"), ("Mai vs Soy", "Maize vs Soybean"), ("Mai vs Cow", "Maize vs Cowpea"),
            ("Soy vs Cow", "Soybean vs Cowpea"), ("p_value", "P"), ("p (two-sided)", "P"), ("p_", "P "),
            ("UD ", "Under drought: "), ("Stars_", ""), ("genotype × treatment", "genotype × water regime"),
            ("x treatment", "x water regime"), ("Soil×Species", "Soil × Species"), ("Origin×Soil", "Origin × Soil"),
            ("G×Soil", "G × Soil")]


def _wording(x):
    x = str(x)
    for a, b in _WORDING:
        x = x.replace(a, b)
    return x


def _write_supplementary_tables(output_dir):
    """All kept tables in one editable Word file and one Excel file (one sheet per table)."""
    order = sorted([n for n in KEEP_TABLES if n in SUPP_TABLES],
                   key=lambda n: int(TABLE_NUMBERS.get(n, "S99")[1:]))
    if not order:
        return

    def cell(v):
        if v is None:
            return ""
        try:
            if isinstance(v, float) and np.isnan(v):
                return ""
        except Exception:
            pass
        if isinstance(v, (float, np.floating)):
            if float(v).is_integer():
                return str(int(v))
            return f"{v:.3g}" if abs(v) < 1e-3 and v != 0 else f"{v:.3f}".rstrip("0").rstrip(".")
        return str(v)

    def prep(name):
        df, title, foot = SUPP_TABLES[name]
        df = df.copy()
        trait_names = {"C above bulk": "C enrichment", "Rhiz C": "C concentration", "RhizoM": "Rhizosheath mass",
                       "Rhiz Mass": "Rhizosheath mass", "Total C": "Total C"}
        for c in ("Trait",):
            if c in df.columns:
                df[c] = df[c].map(lambda v: trait_names.get(str(v), v))
        if name in ("Table_Global_ANOVA", "Table_SoilSpecies_Drought_ANOVA"):
            # effects as rows, traits as columns (readable on one page); diagnostics are printed in the console
            drop = [c for c in df.columns if c in ("p(norm)", "p(BP)", "Assump", "Method", "SD residual")]
            df = df.drop(columns=drop).set_index("Trait").T.reset_index().rename(columns={"index": "Effect"})
            df.columns.name = None
        hdr_names = {"n TRL": "n root length", "n RhizoM": "n rhizosheath mass", "n Rhiz C": "n C concentration",
                     "n RhizoM/L": "n RhizoM/L", "n Total C": "n total C", "n TC/L": "n TC/L"}
        df.columns = [_wording(hdr_names.get(c, c)) for c in df.columns]
        if "Effect" in df.columns:
            df["Effect"] = df["Effect"].map(_wording)
        t = TABLE_TITLES.get(name, title)
        t = t.split(". ", 1)[1] if t.startswith("Table S") and ". " in t else t
        num = TABLE_NUMBERS.get(name, "S[ ]")
        return df, f"Table {num}. {_wording(t)}", (_wording(foot) if foot else None)

    # ---- Excel (always)
    xlsx = os.path.join(output_dir, "Supplementary_Tables.xlsx")
    with pd.ExcelWriter(xlsx, engine="openpyxl") as w:
        for name in order:
            df, title, foot = prep(name)
            sheet = TABLE_NUMBERS.get(name, name.replace("Table_", ""))[:31]
            pd.DataFrame([[title]]).to_excel(w, sheet_name=sheet, index=False, header=False, startrow=0)
            df.to_excel(w, sheet_name=sheet, index=False, startrow=2)
            if foot:
                pd.DataFrame([[foot]]).to_excel(w, sheet_name=sheet, index=False, header=False,
                                                startrow=len(df) + 4)
    print(f"  [Saved] Supplementary_Tables.xlsx ({len(order)} tables, one sheet each)")

    # ---- Word (editable tables with full grid)
    try:
        from docx import Document
        from docx.shared import Pt, Cm
        from docx.enum.section import WD_ORIENT
        from docx.enum.table import WD_TABLE_ALIGNMENT, WD_CELL_VERTICAL_ALIGNMENT
        from docx.enum.text import WD_ALIGN_PARAGRAPH
        from docx.oxml.ns import qn
        from docx.oxml import OxmlElement
    except ImportError:
        print("  [WARN] python-docx not installed -> Word file skipped. In the Spyder console run:  "
              "%pip install python-docx   then restart the kernel and run again.")
        return

    def shade(c, hex_fill):
        tcPr = c._tc.get_or_add_tcPr()
        sh = OxmlElement("w:shd"); sh.set(qn("w:val"), "clear"); sh.set(qn("w:color"), "auto")
        sh.set(qn("w:fill"), hex_fill); tcPr.append(sh)

    def repeat_header(row):
        trPr = row._tr.get_or_add_trPr()
        h = OxmlElement("w:tblHeader"); h.set(qn("w:val"), "true"); trPr.append(h)

    def no_split(row):
        trPr = row._tr.get_or_add_trPr()
        c = OxmlElement("w:cantSplit"); c.set(qn("w:val"), "true"); trPr.append(c)

    doc = Document()
    sec = doc.sections[0]
    sec.orientation = WD_ORIENT.LANDSCAPE
    sec.page_width, sec.page_height = Cm(29.7), Cm(21.0)
    for m in ("left_margin", "right_margin", "top_margin", "bottom_margin"):
        setattr(sec, m, Cm(1.5))
    st = doc.styles["Normal"]; st.font.name = "Times New Roman"; st.font.size = Pt(10)
    st.element.rPr.rFonts.set(qn("w:eastAsia"), "Times New Roman")
    st.paragraph_format.space_after = Pt(0)

    for k, name in enumerate(order):
        df, title, foot = prep(name)
        if k:
            doc.add_page_break()
        p = doc.add_paragraph(); p.paragraph_format.space_after = Pt(6)
        r = p.add_run(title); r.bold = True; r.font.size = Pt(11)
        ncol = df.shape[1]
        fs = Pt(9) if ncol <= 8 else Pt(8) if ncol <= 12 else Pt(7) if ncol <= 16 else Pt(6)
        t = doc.add_table(rows=1, cols=ncol)
        t.style = "Table Grid"
        t.alignment = WD_TABLE_ALIGNMENT.CENTER
        hdr = t.rows[0]; repeat_header(hdr); no_split(hdr)
        for j, c in enumerate(df.columns):
            cl = hdr.cells[j]; cl.text = ""; shade(cl, "D9D9D9")
            cl.vertical_alignment = WD_CELL_VERTICAL_ALIGNMENT.CENTER
            pp = cl.paragraphs[0]; pp.alignment = WD_ALIGN_PARAGRAPH.CENTER
            run = pp.add_run(str(c)); run.bold = True; run.font.size = fs
        first_text_cols = 1 if "Effect" in df.columns else (3 if ncol > 3 else 1)
        for i, (_, row) in enumerate(df.iterrows()):
            rr = t.add_row(); no_split(rr)
            total_row = str(row.values[0]).startswith("All species")
            for j, v in enumerate(row):
                cl = rr.cells[j]; cl.text = ""
                cl.vertical_alignment = WD_CELL_VERTICAL_ALIGNMENT.CENTER
                pp = cl.paragraphs[0]
                pp.alignment = WD_ALIGN_PARAGRAPH.LEFT if j < first_text_cols else WD_ALIGN_PARAGRAPH.CENTER
                run = pp.add_run(cell(v)); run.font.size = fs
                if total_row:
                    run.bold = True; shade(cl, "F2F2F2")
        if foot:
            fp = doc.add_paragraph(); fp.paragraph_format.space_before = Pt(4)
            fr = fp.add_run(foot); fr.italic = True; fr.font.size = Pt(8)
    out = os.path.join(output_dir, "Supplementary_Tables.docx")
    doc.save(out)
    print(f"  [Saved] Supplementary_Tables.docx ({len(order)} editable tables)")


SOILS = ["Silt Loam", "Sandy Loam"]
COL_NAMES = [
    "Soil type", "Moisture content", "Genotype",
    "Total Root Length", "Rhizosheath Mass", "RhizoM/Length", "Total Carbon", "TC/Length",
    "Total Nitrogen", "TN/Length", "Ct mgC/g",
]
TRAITS = [
    "Total Root Length", "Rhizosheath Mass",
    "RhizoM/Length", "Total Carbon", "TC/Length", "Rhizosheath C", "C excess"
]
# "C excess" = rhizosheath C concentration minus bulk-soil C (mg C per g rhizosheath above bulk soil).
# It is the bulk-corrected concentration analysed on its own (examined separately because
# TC/L = C excess x RhizoM/L shares both the mass term and the root-length denominator with RhizoM/L).
# Main drought figure: absolute root and rhizosheath traits + rhizosheath C concentration
# (measured, NOT bulk-subtracted) shown against the bulk-soil C as a dashed line.
FIG1_TRAITS = ["Total Root Length", "RhizoM/Length", "Rhizosheath Mass", "Rhizosheath C", "TC/Length"]   # Fig. 4 (main)
# Supplementary figure: rhizosheath C concentration with the bulk-soil line and enrichment stars
FIGS_CARBON_TRAITS = ["Total Carbon"]   # supplementary: total rhizosheath C
# Data-entry errors removed before any analysis (listed in the console output):
#   rows with no genotype, soil or water-regime label, and genotype labels not in the design.
EXCLUDE_GENOTYPES = {"Soybean": ["G4"]}      # no 4th soybean genotype exists (single mislabelled mesocosm)
EXCLUSION_LOG = []                            # filled by load_data()
CONC_TRAIT = "Rhizosheath C"
# Nitrogen traits (fitted with the same model) -> Supplementary Fig. S4 + Table S11.
EXTRA_TRAITS_N = ["Total Nitrogen", "TN/Length", "C:N Ratio"]
# Carbon traits drawn on a log y-axis in the bar figures (large species range).
CARBON_LOG_TRAITS = {"Total Carbon", "TC/Length"}
# Traits drawn on a log y-axis in the nitrogen figure (Fig. S4):
# carbon AND nitrogen totals + their per-length ratios. C:N stays linear.
LOG_Y_TRAITS = {"Total Carbon", "TC/Length", "Total Nitrogen", "TN/Length"}


TRAIT_SHORT = {
    "Total Root Length": "TRL",
    "Rhizosheath Mass": "RhizoM",
    "RhizoM/Length": "RhizoM/L",
    "Total Carbon": "Total C",
    "TC/Length": "TC/L",
    "Total Nitrogen": "Total N",
    "TN/Length":     "TN/L",
    "C:N Ratio":     "C:N",
    "Rhizosheath C": "Rhiz C",
    "C excess":      "C above bulk",
}

# y-axis labels for the bar figures
TRAIT_YLABEL = {
    "Total Root Length": "TRL (m)",
    "Rhizosheath Mass":  "RhizoM (g)",
    "RhizoM/Length":     "RhizoM/L (g/m)",
    "Total Carbon":      "Total C (mg)",
    "TC/Length":         "TC/L (mg/m)",
    "Total Nitrogen":    "Total N (mg)",
    "TN/Length":         "TN/L (mg/m)",
    "C:N Ratio":         "C:N (g/g)",
    "Rhizosheath C":     "Rhizosheath C (mg g$^{-1}$)",
    "C excess":          "C above bulk soil (mg g$^{-1}$)",
}

# Default font sizes (the bar and PCA figures set larger sizes themselves)
FS = 12
FS_SUP     = 12     # figure-level titles
FS_TITLE   = 12     # panel titles / panel letters (bold)
FS_AXIS    = 12     # x / y axis labels
FS_TICK    = 12     # all tick labels (numeric ticks + categorical soil names)
FS_LEGEND  = 12     # legend entries
FS_ANNOT   = 12     # CLD letters, significance stars, and in-panel labels
try:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Helvetica", "Arial", "Liberation Sans",
                            "Nimbus Sans", "DejaVu Sans"],
        "mathtext.fontset": "dejavusans",    # sans-style math/symbols to match
        "font.size": FS, "axes.titlesize": FS_TITLE, "axes.labelsize": FS_AXIS,
        "xtick.labelsize": FS_TICK, "ytick.labelsize": FS_TICK,
        "legend.fontsize": FS_LEGEND, "figure.titlesize": FS_SUP,
        "axes.linewidth": 0.9, "axes.edgecolor": "#333333",
        "xtick.color": "#333333", "ytick.color": "#333333",
        "xtick.major.width": 0.9, "ytick.major.width": 0.9,
        "axes.axisbelow": True,
    })
except Exception:
    pass

COLOR_OPT = "#0072B2"
COLOR_DRT = "#CC3311"
COLOR_MAIZE = "#332288"
COLOR_SOYBEAN = "#44AA99"
COLOR_COWPEA = "#AA4499"

SOIL_COLORS = {"Silt Loam": "#8B5A2B", "Sandy Loam": "#C9A97C"}
TREAT_COLORS = {"Optimum": COLOR_OPT, "Severe Drought": COLOR_DRT}
SPECIES_ORDER = ["Maize", "Soybean", "Cowpea"]
SPECIES_COLORS = {"Maize": COLOR_MAIZE, "Soybean": COLOR_SOYBEAN, "Cowpea": COLOR_COWPEA}
# Marker per species (circle maize, diamond soybean, inverted triangle cowpea), used in all figures
SPECIES_MARKERS = {"Maize": "o", "Soybean": "D", "Cowpea": "v"}


# Display labels for the two moisture treatments in ALL plots
TREAT_DISPLAY = {"Optimum": "Well watered", "Severe Drought": "Drought"}
SOIL_SHORT = {"Silt Loam": "Silt", "Sandy Loam": "Sand"}

FORMULA_GLOBAL = (
    "Y ~ C(Treat, Sum)"
    " * C(Soil, Sum)"
    " * C(Cultivar, Sum)"
)


# Order in which transformations are tried
TRANSFORM_TRY_ORDER = ("none", "log1p", "sqrt", "boxcox", "yeojohnson")
ALPHA_NORM = 0.05
ALPHA_HETERO = 0.05

# Bulk-soil carbon content (mg C per g soil). Used to subtract the bulk-soil
# carbon carried by the rhizosheath from Total Carbon, per replicate.
BULK_SOIL_CARBON_MGC_PER_G = {
    "Silt Loam": 13.04,
    "Sandy Loam": 9.96,
}

# Bulk-soil nitrogen content (mg N per g soil). Same idea as carbon: subtract
# the bulk-soil nitrogen carried by the rhizosheath from Total Nitrogen, per
# replicate.
BULK_SOIL_NITROGEN_MGN_PER_G = {
    "Silt Loam": 1.212,
    "Sandy Loam": 0.83,
}

# Traits whose MEAN is floored at zero for display and fold-change tables.
# The bulk-soil correction can push a group mean slightly below zero; for these
# traits we show 0 instead of a negative value. This clamps the MEAN only --
# individual replicates, SE bars, and the statistical models are unchanged.
CLAMP_ZERO_TRAITS = {"Total Carbon", "TC/Length", "Total Nitrogen", "TN/Length"}


def _clamp_mean(trait, value):
    """Floor a trait's mean at 0 for CLAMP_ZERO_TRAITS; pass everything else through."""
    try:
        if trait in CLAMP_ZERO_TRAITS and np.isfinite(value) and value < 0:
            return 0.0
    except (TypeError, ValueError):
        pass
    return value


def _yerr_nonneg(vals, errs):
    """Build asymmetric SE error bars for non-negative traits.

    * Bars at zero (e.g. Total C / TC/L means floored to 0) get NO whisker at
      all -- a whisker over an empty bar is meaningless, so it reads as a clean
      zero on the baseline.
    * For positive bars the lower arm is capped at the bar height so it never
      crosses 0, while the upper arm keeps the full SE.
    Returns a (2, N) array suitable for matplotlib's ``yerr``.
    """
    v = np.where(np.isfinite(np.asarray(vals, float)), vals, 0.0)
    e = np.where(np.isfinite(np.asarray(errs, float)), errs, 0.0)
    zero_bar = v <= 0.0
    lower = np.minimum(e, np.clip(v, 0.0, None))   # stop lower arm at 0
    lower = np.where(zero_bar, 0.0, lower)
    upper = np.where(zero_bar, 0.0, e)             # no upward whisker on zero bars
    return np.vstack([lower, upper])

def apply_unit_conversions(df):
    """Units and bulk-soil correction for one sheet, per mesocosm.
    TRL: mm -> m. Total C and N (mg) minus the bulk-soil C and N carried by the rhizosheath:
        corrected C = measured C - bulk-soil C (mg/g) x rhizosheath mass (g)      (same for N)
    Recomputed ratios: RhizoM/L (g/m), TC/L and TN/L (mg/m), C:N (corrected C / corrected N)."""
    df = df.copy()
    for c in ["Total Root Length", "Rhizosheath Mass", "Total Carbon", "Total Nitrogen"]:
        if c in df.columns:
            df[c] = pd.to_numeric(df[c], errors="coerce")
    mass = df["Rhizosheath Mass"]
    df["Total Carbon"] = df["Total Carbon"] - (df["Soil type"].map(BULK_SOIL_CARBON_MGC_PER_G) * mass).fillna(0.0)
    has_n = "Total Nitrogen" in df.columns
    if has_n:
        df["Total Nitrogen"] = df["Total Nitrogen"] - (df["Soil type"].map(BULK_SOIL_NITROGEN_MGN_PER_G) * mass).fillna(0.0)
    df["Total Root Length"] = df["Total Root Length"] / 1000.0
    trl = df["Total Root Length"]
    with np.errstate(divide="ignore", invalid="ignore"):
        ok = (trl > 0) & np.isfinite(trl)
        df["RhizoM/Length"] = np.where(ok, mass / trl, np.nan)
        df["TC/Length"] = np.where(ok, df["Total Carbon"] / trl, np.nan)
        if has_n:
            tc, tn = df["Total Carbon"], df["Total Nitrogen"]
            df["TN/Length"] = np.where(ok, tn / trl, np.nan)
            ok_cn = (tn > 1e-6) & np.isfinite(tn) & (tc >= 0) & np.isfinite(tc)
            df["C:N Ratio"] = np.where(ok_cn, tc / tn, np.nan)
    return df


# =============================================================================
# HELPERS
# =============================================================================
def _ensure_numeric(df, cols):
    out = df.copy()
    for c in cols:
        if c in out.columns:
            out[c] = pd.to_numeric(out[c], errors="coerce")
    return out

def _canon_treatment(x):
    if pd.isna(x):
        return None
    s = str(x).strip().lower()
    if any(k in s for k in ("optimum", "optimal", "well watered", "well-watered", "control")):
        return "Optimum"
    if "severe" in s or "drought" in s:
        return "Severe Drought"
    return None

def _stars(p):
    try:
        p = float(p)
    except Exception:
        return ""
    if not np.isfinite(p):
        return ""
    if p < 0.001:
        return "***"
    if p < 0.01:
        return "**"
    if p < 0.05:
        return "*"
    return ""

def _fmt_p(p):
    try:
        p = float(p)
    except Exception:
        return "n.a."
    if not np.isfinite(p):
        return "n.a."
    if p < 0.001:
        return "<0.001"
    return f"{p:.3f}"

def _fmt_f(x, nd=3):
    return f"{x:.{nd}f}" if (x is not None and np.isfinite(x)) else ""

def _holm_adjust(pvals):
    p = np.asarray(pvals, float)
    m = p.size
    if m == 0:
        return p
    order = np.argsort(p)
    running_max, adj = 0.0, np.empty_like(p)
    for i, idx in enumerate(order):
        running_max = max(running_max, (m - i) * p[idx])
        adj[idx] = np.clip(running_max, 0, 1)
    return adj


# =============================================================================
# RESIDUAL DIAGNOSTICS + TRANSFORMATION CASCADE
# =============================================================================
def _apply_transform(y, name):
    y = np.asarray(y, float)
    ok = np.isfinite(y)
    y_ok = y[ok]
    if y_ok.size == 0:
        return y, {"transform": name, "details": "all_nan"}
    if name == "none":
        return y, {"transform": "none", "details": ""}
    if name == "log1p":
        if y_ok.min() < 0:
            return None, {"transform": "log1p", "details": "min<0"}
        return np.where(ok, np.log1p(y), np.nan), {"transform": "log1p", "details": ""}
    if name == "sqrt":
        if y_ok.min() < 0:
            return None, {"transform": "sqrt", "details": "min<0"}
        return np.where(ok, np.sqrt(y), np.nan), {"transform": "sqrt", "details": ""}
    if name == "boxcox":
        shift = max(0.0, 1.0 - y_ok.min())
        y_pos = y_ok + shift
        if y_pos.min() <= 0:
            return None, {"transform": "boxcox", "details": "cannot_make_positive"}
        try:
            yt, lam = stats.boxcox(y_pos)
            out = np.full_like(y, np.nan, float)
            out[ok] = yt
            return out, {"transform": "boxcox", "details": f"shift={shift:.4g};lambda={lam:.4g}"}
        except Exception as e:
            return None, {"transform": "boxcox", "details": f"failed:{type(e).__name__}"}
    if name == "yeojohnson":
        try:
            yt, lam = stats.yeojohnson(y_ok)
            out = np.full_like(y, np.nan, float)
            out[ok] = yt
            return out, {"transform": "yeojohnson", "details": f"lambda={lam:.4g}"}
        except Exception as e:
            return None, {"transform": "yeojohnson", "details": f"failed:{type(e).__name__}"}
    return None, {"transform": name, "details": "unknown"}


N2P = "\u03b7\u00b2p"   # η²p


def _anova_cell(fit, term_formula):
    """One compact cell: 'P  *  (η²p = value)', Wald F-test from the mixed model."""
    r = fit.term_test(term_formula)
    F, df1, df2 = r.fvalue, r.df_num, r.df_denom
    eta = (F * df1) / (F * df1 + df2) if np.isfinite(F) else np.nan
    st = _stars(r.pvalue)
    return f"{_fmt_p(r.pvalue)}{' ' + st if st else ''} ({N2P}={_fmt_f(eta, 3)})"


# =============================================================================
# LINEAR MIXED MODEL — genotype (nested in species) as random effect
#   Fixed:  Y ~ Treat * Soil * Cultivar   (same sum-to-zero coding as before)
#   Random: Genotype(Species)              genotypes differ in level
#           Genotype(Species) x Treatment  genotypes differ in drought response
#           Genotype(Species) x Soil       genotypes differ in soil response
#   Fitted by REML (direct likelihood maximisation, fast and stable).
#   Fixed terms: Wald F-tests, denominator df = n genotypes - n species
#   (containment approximation). Random terms: likelihood-ratio tests (ML,
#   50:50 chi2 boundary mixture).
#   The fitted object mimics the statsmodels OLS interface used everywhere else
#   (t_test, f_test, model.data.frame, model.data.design_info), so all tables,
#   contrasts and CLD letters automatically come from the mixed model.
# =============================================================================
ORIGIN_TERMS = ["Origin (Maize)", "Origin×Treat", "Origin×Soil", "Origin×Treat×Soil"]
RANDOM_TERMS = {"Genotype(Sp)": ("geno", None), "G×Treat(Sp)": ("geno", "_drt"), "G×Soil(Sp)": ("geno_soil", None)}


class _Res:
    def __init__(self, **kw):
        self.__dict__.update(kw)


def _z_matrix(frame, spec):
    """Random-effect design matrix Z (mesocosms x levels) for one random term."""
    kind, slope = spec
    key = frame["Geno"].astype(str) if kind == "geno" else frame["Geno"].astype(str) + " × " + frame["Soil"].astype(str)
    Z = pd.get_dummies(key).to_numpy(float)
    if slope:
        Z = Z * frame[slope].to_numpy(float)[:, None]
    return Z


def _fit_vc_lmm(y, X, Ks, reml=True, start_fracs=(0.2, 0.02, 1e-4)):
    """y = Xb + sum_k u_k + e,  V = s0*I + sum_k s_k*K_k.  Returns dict or None."""
    names, Kl = list(Ks), [Ks[k] for k in Ks]
    n, p = X.shape
    vy = float(np.var(y))
    lo, hi = np.log(vy * 1e-8), np.log(vy * 10)

    def parts(th):
        s = np.exp(th)
        V = s[0] * np.eye(n)
        for sk, K in zip(s[1:], Kl):
            V = V + sk * K
        cV = cho_factor(V, lower=True)
        ViX = cho_solve(cV, X)
        XtViX = X.T @ ViX
        cX = cho_factor(XtViX, lower=True)
        b = cho_solve(cX, ViX.T @ y)
        r = y - X @ b
        val = 2 * np.log(np.diag(cV[0])).sum() + r @ cho_solve(cV, r)
        if reml:
            val += 2 * np.log(np.diag(cX[0])).sum()
        return 0.5 * val, b, XtViX, r

    def nll(th):
        try:
            return parts(th)[0]
        except Exception:
            return 1e12

    best = None
    starts = [np.r_[np.log(vy * 0.5), np.full(len(Kl), np.log(vy * f))] for f in start_fracs]
    for th0 in starts:
        r = minimize(nll, th0, method="L-BFGS-B", bounds=[(lo, hi)] * (len(Kl) + 1))
        if best is None or r.fun < best.fun:
            best = r
    if best is None or best.fun >= 1e11:
        return None
    _, b, XtViX, resid = parts(best.x)
    s = np.where(best.x <= lo + 1e-6, 0.0, np.exp(best.x))
    return {"llf": -float(best.fun), "b": b, "V_b": np.linalg.inv(XtViX),
            "var": dict(zip(names, s[1:])), "var_resid": float(s[0]), "resid": resid}


class MixedFit:
    """Mixed-model result with the parts of the statsmodels OLS API this script uses."""

    def __init__(self, ols_fit, frame, y, n_geno, with_lrt=True):
        self.ols = ols_fit
        # design info: location differs between statsmodels versions -> rebuild if needed
        di = getattr(ols_fit.model.data, "design_info", None) or getattr(ols_fit.model, "design_info", None)
        if di is None:
            from patsy import dmatrix
            di = dmatrix(FORMULA_GLOBAL.split("~", 1)[1], frame).design_info
        X = np.asarray(build_design_matrices([di], frame, return_type="dataframe")[0], float)
        # --- maize origin (African vs European), nested in species, as extra fixed columns ---
        #   o = +0.5 African, -0.5 European, 0 for legumes; crossed with drought and soil (+-0.5 coding).
        #   Species contrasts are unchanged: with o = 0 maize = mean of its two origin groups.
        geno = frame["Geno"].astype(str)
        is_af = geno.str.startswith("Maize | African").to_numpy()
        is_eu = geno.str.startswith("Maize | German").to_numpy()
        self.origin_cols = {}
        if is_af.any() and is_eu.any():
            o = np.where(is_af, 0.5, np.where(is_eu, -0.5, 0.0))
            tt = np.where(frame["Treat"].astype(str) == "Severe Drought", 0.5, -0.5)
            ss = np.where(frame["Soil"].astype(str) == "Sandy Loam", 0.5, -0.5)
            p0 = X.shape[1]
            X = np.column_stack([X, o, o * tt, o * ss, o * tt * ss])
            self.origin_cols = {lab: p0 + i for i, lab in enumerate(ORIGIN_TERMS)}
        self.n_fixed_formula = X.shape[1] - len(self.origin_cols)
        frame = frame.copy()
        frame["_drt"] = np.where(frame["Treat"].astype(str) == "Severe Drought", 0.5, -0.5)
        y_sd = float(np.std(y, ddof=1)) or 1.0                  # fit on standardized y, scale back
        ys = (y - np.mean(y)) / y_sd
        Ks = {}
        for lab, spec in RANDOM_TERMS.items():
            Z = _z_matrix(frame, spec)
            Ks[lab] = Z @ Z.T
        main = _fit_vc_lmm(ys, X, Ks, reml=True)
        if main is None:
            raise RuntimeError("mixed model could not be estimated")
        # conditional residuals (fixed AND random effects removed), used for the model checks
        n = len(ys)
        V = main["var_resid"] * np.eye(n)
        for lab in Ks:
            V = V + main["var"][lab] * Ks[lab]
        Vi = np.linalg.inv(V)
        ViX = Vi @ X
        P = Vi - ViX @ np.linalg.solve(X.T @ ViX, ViX.T)
        Py = P @ ys
        zu = sum(main["var"][lab] * (Ks[lab] @ Py) for lab in Ks)
        self.resid_cond = (ys - X @ main["b"] - zu) * y_sd
        self.params = main["b"] * y_sd
        self._V = main["V_b"] * y_sd ** 2
        self.n_geno = n_geno
        # containment df: genotypes - species - (1 if the maize origin effect is in the model)
        self.ddf = float(max(sum(n_geno.values()) - len(n_geno) - (1 if self.origin_cols else 0), 1))
        self.df_resid = self.ddf
        self.nobs = float(len(y))
        self.resid = main["resid"] * y_sd
        self.sd = {lab: float(np.sqrt(v)) * y_sd for lab, v in main["var"].items()}
        self.sd_resid = float(np.sqrt(main["var_resid"])) * y_sd
        # likelihood-ratio tests of the random terms (ML, same fixed effects)
        self.lrt_p = {lab: np.nan for lab in Ks}
        full = _fit_vc_lmm(ys, X, Ks, reml=False) if with_lrt else None
        for lab in (Ks if with_lrt else []):
            red = _fit_vc_lmm(ys, X, {k: v for k, v in Ks.items() if k != lab}, reml=False)
            x = 2 * (full["llf"] - red["llf"]) if (full and red) else np.nan
            # 50:50 mixture of chi2(0) and chi2(1): p = 1 when the statistic is 0 (variance estimated as 0)
            self.lrt_p[lab] = (1.0 if x <= 1e-8 else 0.5 * stats.chi2.sf(x, 1)) if np.isfinite(x) else np.nan
        self.model = _Res(data=_Res(frame=ols_fit.model.data.frame, design_info=di), exog=X)

    def cov_params(self):
        return self._V

    def _pad(self, L):
        L = np.atleast_2d(np.asarray(L, float))
        if L.shape[1] < len(self.params):
            L = np.hstack([L, np.zeros((L.shape[0], len(self.params) - L.shape[1]))])
        return L

    def t_test(self, L):
        L = self._pad(L)
        est = L @ self.params
        se = np.sqrt(np.diag(L @ self._V @ L.T))
        t = est / se
        return _Res(effect=est, sd=se, tvalue=t, pvalue=2 * stats.t.sf(np.abs(t), self.ddf))

    def f_test(self, L):
        L = self._pad(L)
        Lb = L @ self.params
        W = float(Lb @ np.linalg.pinv(L @ self._V @ L.T) @ Lb)
        df1 = float(np.linalg.matrix_rank(L))
        F = W / df1
        return _Res(fvalue=F, pvalue=float(stats.f.sf(F, df1, self.ddf)), df_num=df1, df_denom=self.ddf)

    def origin_test(self, lab):
        """F-test of one maize-origin term; also returns the estimate (African - European)."""
        if lab not in self.origin_cols:
            return None
        L = np.zeros(len(self.params)); L[self.origin_cols[lab]] = 1.0
        r = self.f_test(L)
        r.estimate = float(self.params[self.origin_cols[lab]])
        return r

    def term_test(self, term):
        sl = self.model.data.design_info.term_name_slices[term]
        return self.f_test(np.eye(len(self.params))[sl])


def _origin_cell(fit, lab):
    """'Afr−Eur=0.123; p=0.045 * (η²p=..)' for one maize-origin term."""
    r = fit.origin_test(lab)
    if r is None:
        return ""
    eta = (r.fvalue * r.df_num) / (r.fvalue * r.df_num + r.df_denom) if np.isfinite(r.fvalue) else np.nan
    st = _stars(r.pvalue)
    return f"Afr−Eur={_fmt_f(r.estimate, 3)}; p={_fmt_p(r.pvalue)}{' ' + st if st else ''} ({N2P}={_fmt_f(eta, 3)})"


def _random_cell(fit, lab):
    """'SD=0.123; p=0.045 *' for one random term."""
    p = fit.lrt_p.get(lab, np.nan)
    st = _stars(p)
    return f"SD={_fmt_f(fit.sd.get(lab, np.nan), 3)}; p={_fmt_p(p)}{' ' + st if st else ''}"


# =============================================================================
# MODEL FITTING — linear mixed model with transformation cascade
# =============================================================================
def build_global_crop_df(species_data):
    frames = []
    for sp in SPECIES_ORDER:
        if sp not in species_data:
            continue
        df = _ensure_numeric(species_data[sp].copy(), TRAITS)
        df["_treat"] = df["Moisture content"].map(_canon_treatment)
        df = df[df["_treat"].isin(["Optimum", "Severe Drought"]) & df["Soil type"].isin(SOILS)].copy()
        if df.empty:
            continue
        df["Treat"] = df["_treat"]
        df["Soil"] = df["Soil type"]
        df["Cultivar"] = sp
        df["_Species"] = sp
        # genotype nested in species: labels are unique per species
        df["Geno"] = np.where(df["Genotype"].notna(), sp + " | " + df["Genotype"].astype(str).str.strip(), None) \
            if "Genotype" in df.columns else None
        frames.append(df)
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()


def _mixed_diagnostics(mixed):
    """Normality (Shapiro-Wilk) and equal variance (Breusch-Pagan) of the conditional residuals."""
    r = np.asarray(mixed.resid_cond, float)
    p_norm = float(stats.shapiro(r).pvalue)
    try:
        p_het = float(het_breuschpagan(r, mixed.model.exog)[1])
    except Exception:
        p_het = np.nan
    return {"p_norm": p_norm, "p_hetero": p_het,
            "assumptions_met": bool(p_norm >= ALPHA_NORM and np.isfinite(p_het) and p_het >= ALPHA_HETERO)}


def _fit_trait_models_with_diagnostics(df, traits, formula, cat_orders):
    """
    Fit one MIXED model per trait. The transform is chosen on the mixed model itself:
    cascade none -> log1p -> sqrt -> boxcox -> yeojohnson; the first transform whose conditional
    residuals pass normality (Shapiro-Wilk) and equal-variance (Breusch-Pagan) checks is used,
    otherwise the one with the best combined p-values.
    Returns dict: trait -> {fit, transform, diag, meta, method}
    """
    results = {}
    base = df.copy()
    for col, cats in cat_orders.items():
        if col in base.columns:
            base[col] = pd.Categorical(base[col], categories=cats, ordered=True)

    needed = list(cat_orders.keys())
    for t in traits:
        tmp = base.dropna(subset=needed + [t]).copy()
        if "Geno" in tmp.columns:
            tmp = tmp[tmp["Geno"].notna()].copy()
        if tmp.empty:
            results[t] = None
            continue
        y_raw = tmp[t].to_numpy(float)
        best = None
        try:
            for tname in TRANSFORM_TRY_ORDER:
                yT, meta = _apply_transform(y_raw, tname)
                if yT is None or not np.all(np.isfinite(yT)):
                    continue
                work = tmp.copy()
                work["Y"] = yT
                ols = smf.ols(formula, data=work).fit()          # only provides the design / frame
                frame = ols.model.data.frame
                n_geno = {sp: int(frame.loc[frame["Cultivar"].astype(str) == sp, "Geno"].nunique())
                          for sp in SPECIES_ORDER}
                mixed = MixedFit(ols, frame, np.asarray(ols.model.endog, float), n_geno, with_lrt=False)
                diag = _mixed_diagnostics(mixed)
                score = sum(v for v in (diag["p_norm"], diag["p_hetero"]) if np.isfinite(v))
                if best is None or diag["assumptions_met"] or score > best["score"]:
                    best = dict(ols=ols, frame=frame, n_geno=n_geno, tname=tname, meta=meta,
                                diag=diag, score=score)
                if diag["assumptions_met"]:
                    break
            # final fit with the chosen transform, including likelihood-ratio tests of the random terms
            mixed = MixedFit(best["ols"], best["frame"], np.asarray(best["ols"].model.endog, float),
                             best["n_geno"], with_lrt=True)
            results[t] = {
                "fit": mixed, "ols": best["ols"], "transform": best["tname"],
                "diag": _mixed_diagnostics(mixed), "method": "mixed_REML",
            }
        except Exception as e:
            print(f"    [{TRAIT_SHORT.get(t, t)}] model failed: {e}")
            results[t] = None
    return results


def _contrast_p(fit_info, row_a, row_b):
    """P value of group b vs group a (dicts of factor levels) from the fitted mixed model."""
    if fit_info is None:
        return np.nan
    fit = fit_info["fit"] if isinstance(fit_info, dict) else fit_info
    try:
        new = pd.DataFrame([row_a, row_b])
        src = fit.model.data.frame
        for c in new.columns:
            if c in src.columns and hasattr(src[c].dtype, "categories"):
                new[c] = pd.Categorical(new[c], categories=src[c].cat.categories, ordered=src[c].cat.ordered)
        dm = build_design_matrices([fit.model.data.design_info], new, return_type="dataframe")[0]
        return float(np.asarray(fit.t_test(np.asarray(dm.iloc[1] - dm.iloc[0], float)).pvalue).squeeze())
    except Exception:
        return np.nan


def _get_drought_simple_pvals(global_fits, soil, cultivar):
    out = {}
    for t, fit_info in global_fits.items():
        out[t] = _contrast_p(
            fit_info,
            {"Treat": "Optimum", "Soil": soil, "Cultivar": cultivar},
            {"Treat": "Severe Drought", "Soil": soil, "Cultivar": cultivar},
        )
    return out


# =============================================================================
# COMPACT LETTER DISPLAYS FROM THE GLOBAL MODEL
# =============================================================================
def _cld_from_model_pairwise(fit_info, group_col, groups, fixed_cols, alpha=0.05):
    """CLD letters from Holm-adjusted pairwise contrasts of `group_col`, other factors fixed."""
    if fit_info is None or len(groups) < 2:
        return {g: "" for g in groups}
    pairs, ps = [], []
    for i, j in itertools.combinations(range(len(groups)), 2):
        p = _contrast_p(fit_info, {**fixed_cols, group_col: groups[i]}, {**fixed_cols, group_col: groups[j]})
        pairs.append((i, j))
        ps.append(p if np.isfinite(p) else 1.0)
    return _cld_letters_from_pairwise(groups, dict(zip(pairs, _holm_adjust(ps))), alpha=alpha)


def _cld_letters_from_pairwise(groups, pair_pvals_adj, alpha=0.05):
    """Compact letter display from Holm-adjusted pairwise P values."""
    k = len(groups)
    ns = np.eye(k, dtype=bool)
    uncovered = set()
    for (i, j), p in pair_pvals_adj.items():
        if p >= alpha:
            ns[i, j] = ns[j, i] = True
            uncovered.add((i, j))
        else:
            ns[i, j] = ns[j, i] = False

    letters = {g: "" for g in groups}
    alphabet = [chr(c) for c in range(ord("a"), ord("z") + 1)]
    li = 0

    while uncovered:
        counts = {}
        for a, b in uncovered:
            counts[a] = counts.get(a, 0) + 1
            counts[b] = counts.get(b, 0) + 1
        seed = max(counts, key=counts.get)
        clique = [seed]
        changed = True
        while changed:
            changed = False
            cands = [(c, sum((tuple(sorted((c, u))) in uncovered) for u in clique))
                     for c in range(k) if c not in clique and all(ns[c, m] for m in clique)]
            if cands:
                best = max(cands, key=lambda x: x[1])
                clique.append(best[0])
                changed = True
        letter = alphabet[li % len(alphabet)]
        for n in clique:
            letters[groups[n]] += letter
        for a, b in itertools.combinations(clique, 2):
            uncovered.discard(tuple(sorted((a, b))))
        li += 1

    for g in groups:
        if not letters[g]:
            letters[g] = alphabet[li % len(alphabet)]
            li += 1
    return letters


def _get_cultivar_cld_from_global_model(global_fits, soil, groups=None):
    """
    CLD letters for the species comparison from the global model,
    holding Treat='Severe Drought' and Soil=soil fixed.
    """
    if groups is None:
        groups = SPECIES_ORDER
    cld_map = {}
    for t, fit_info in global_fits.items():
        cld_map[t] = _cld_from_model_pairwise(
            fit_info,
            group_col="Cultivar",
            groups=groups,
            fixed_cols={"Treat": "Severe Drought", "Soil": soil},
            alpha=0.05
        )
    return cld_map


# =============================================================================
# ANOVA TABLE GENERATION
# =============================================================================
def _generate_anova_table(global_fits, traits=None):
    """Generate ANOVA summary table with diagnostics."""
    traits = traits if traits is not None else TRAITS
    rows = []
    terms_to_report = [
        ("C(Treat, Sum)", "Treatment"),
        ("C(Soil, Sum)", "Soil"),
        ("C(Cultivar, Sum)", "Species"),
        ("C(Treat, Sum):C(Soil, Sum)", "Treat×Soil"),
        ("C(Treat, Sum):C(Cultivar, Sum)", "Treat×Species"),
        ("C(Soil, Sum):C(Cultivar, Sum)", "Soil×Species"),
        ("C(Treat, Sum):C(Soil, Sum):C(Cultivar, Sum)", "Treat×Soil×Species"),
    ]

    for t in traits:
        fit_info = global_fits.get(t)
        if fit_info is None:
            rows.append({
                "Trait": TRAIT_SHORT.get(t, t), "N": "", "Genotypes (M/S/C)": "", "Transform": "",
                "p(norm)": "", "p(BP)": "", "Assump": "",
                "Method": "", **{lab: "" for _, lab in terms_to_report},
                **{lab: "" for lab in ORIGIN_TERMS}, **{lab: "" for lab in RANDOM_TERMS}, "SD residual": ""
            })
            continue

        fit = fit_info["fit"]
        diag = fit_info["diag"]
        tname = fit_info["transform"]
        method = fit_info["method"]

        row = {
            "Trait": TRAIT_SHORT.get(t, t),
            "N": str(int(fit.nobs)),
            "Genotypes (M/S/C)": "/".join(str(fit.n_geno.get(sp, 0)) for sp in SPECIES_ORDER),
            "Transform": tname,
            "p(norm)": _fmt_p(diag["p_norm"]),
            "p(BP)": _fmt_p(diag["p_hetero"]),
            "Assump": "yes" if diag["assumptions_met"] else "no",
            "Method": method,
        }

        for term_formula, term_label in terms_to_report:
            row[term_label] = _anova_cell(fit, term_formula)
        for lab in ORIGIN_TERMS:
            row[lab] = _origin_cell(fit, lab)
        for lab in RANDOM_TERMS:
            row[lab] = _random_cell(fit, lab)
        row["SD residual"] = _fmt_f(fit.sd_resid, 3)

        rows.append(row)

    df_table = pd.DataFrame(rows)
    return df_table


def _drought_soil_species_anova(fit_info):
    """
    Soil, Species and Soil x Species effects AT drought, DERIVED from the already
    fitted global 3-way model (Y ~ Treat x Soil x Cultivar) via simple-effect Wald
    tests at Treat = Severe Drought. No separate model is refitted.
    Returns ({label: (p, eta_p)}, n_drought).
    """
    if fit_info is None:
        return None, ""
    fit  = fit_info["fit"]
    di   = fit.model.data.design_info
    src  = fit.model.data.frame

    cells = [{"Treat": "Severe Drought", "Soil": s, "Cultivar": c}
             for s in ["Sandy Loam", "Silt Loam"]
             for c in ["Maize", "Soybean", "Cowpea"]]
    new = pd.DataFrame(cells)
    for col in new.columns:
        if col in src.columns and hasattr(src[col].dtype, "categories"):
            new[col] = pd.Categorical(new[col],
                                      categories=src[col].cat.categories,
                                      ordered=src[col].cat.ordered)
    try:
        dm = np.asarray(build_design_matrices([di], new, return_type="dataframe")[0], float)
    except Exception:
        return None, ""
    SM, SS, SC, LM, LS, LC = dm           # (soil x species) prediction rows at drought
    sandy = (SM + SS + SC) / 3.0
    silt  = (LM + LS + LC) / 3.0
    maize = (SM + LM) / 2.0
    soy   = (SS + LS) / 2.0
    cow   = (SC + LC) / 2.0
    contrasts = {
        "Soil":           np.array([sandy - silt]),                       # 1 df
        "Species":        np.array([maize - cow, soy - cow]),             # 2 df
        "Soil×Species": np.array([(SM - LM) - (SC - LC),
                                       (SS - LS) - (SC - LC)]),           # 2 df
    }
    tfit = fit
    out = {}
    for lab, Cmat in contrasts.items():
        try:
            r   = tfit.f_test(Cmat)
            F   = float(np.asarray(r.fvalue).squeeze())
            pv  = float(np.asarray(r.pvalue).squeeze())
            df1 = float(getattr(r, "df_num", Cmat.shape[0]))
            df2 = float(getattr(r, "df_denom", fit.df_resid))
            eta = (F * df1) / (F * df1 + df2) if (np.isfinite(F) and (F * df1 + df2) > 0) else np.nan
        except Exception:
            pv, eta = np.nan, np.nan
        out[lab] = (pv, eta)

    try:
        n_dr = int((src["Treat"].astype(str) == "Severe Drought").sum())
    except Exception:
        n_dr = ""
    return out, n_dr


def _generate_soil_species_drought_anova_table(global_fits):
    """Soil x Species ANOVA UNDER DROUGHT, derived from the global 3-way model."""
    labels = ["Soil", "Species", "Soil×Species"]
    rows = []
    for t in TRAITS:
        fi = global_fits.get(t)
        res, n_dr = _drought_soil_species_anova(fi)
        if fi is None or res is None:
            rows.append({"Trait": TRAIT_SHORT.get(t, t), "N(drought)": "",
                         "Transform": "", "Assump": "", "Method": "",
                         **{lab: "" for lab in labels}})
            continue
        diag = fi["diag"]
        row = {
            "Trait": TRAIT_SHORT.get(t, t),
            "N(drought)": str(n_dr),
            "Transform": fi["transform"],
            "Assump": "yes" if diag["assumptions_met"] else "no",
            "Method": fi["method"],
        }
        for lab in labels:
            pv, eta = res[lab]
            st = _stars(pv); star = f" {st}" if st else ""
            row[lab] = f"{_fmt_p(pv)}{star} ({N2P}={_fmt_f(eta, 3)})"
        rows.append(row)
    return pd.DataFrame(rows)


def _generate_cultivar_comparison_table(species_data, global_fits, output_dir):
    """Table S9: means and pairwise species contrasts under drought (Holm-adjusted), per soil and trait."""
    rows = []
    frames = []
    for sp in SPECIES_ORDER:
        if sp not in species_data:
            continue
        df = _ensure_numeric(species_data[sp].copy(), TRAITS)
        df["_treat"] = df["Moisture content"].map(_canon_treatment)
        df["_Species"] = sp
        df = df[(df["_treat"] == "Severe Drought") & df["Soil type"].isin(SOILS)].copy()
        if not df.empty:
            frames.append(df)

    if not frames:
        return pd.DataFrame()
    crop_df = pd.concat(frames, ignore_index=True)

    for soil in SOILS:
        sub = crop_df[crop_df["Soil type"] == soil]
        for t in TRAITS:
            sp_means = {}
            sp_ses = {}
            for sp in SPECIES_ORDER:
                vals = pd.to_numeric(sub[sub["_Species"] == sp][t], errors="coerce").dropna()
                sp_means[sp] = _clamp_mean(t, float(vals.mean())) if len(vals) > 0 else np.nan
                sp_ses[sp] = float(vals.std(ddof=1) / np.sqrt(len(vals))) if len(vals) > 1 else np.nan

            # Pairwise p-values from global model
            pairwise = {}
            for i in range(len(SPECIES_ORDER)):
                for j in range(i + 1, len(SPECIES_ORDER)):
                    sp_a, sp_b = SPECIES_ORDER[i], SPECIES_ORDER[j]
                    p = _contrast_p(
                        global_fits.get(t),
                        {"Treat": "Severe Drought", "Soil": soil, "Cultivar": sp_a},
                        {"Treat": "Severe Drought", "Soil": soil, "Cultivar": sp_b},
                    )
                    pairwise[f"{sp_a[:3]} vs {sp_b[:3]}"] = p
            # Holm adjustment across the three species pairs (same as the letters in Fig. 5)
            pairwise = dict(zip(pairwise.keys(), _holm_adjust(list(pairwise.values()))))

            row = {
                "Soil": soil, "Trait": TRAIT_SHORT.get(t, t),
            }
            for sp in SPECIES_ORDER:
                row[f"Mean_{sp}"] = sp_means[sp]
                row[f"SE_{sp}"] = sp_ses[sp]
            for pair_label, p in pairwise.items():
                row[f"p_{pair_label}"] = p
                row[f"Stars_{pair_label}"] = _stars(p)

            rows.append(row)

    return pd.DataFrame(rows)


# =============================================================================
# SUPPLEMENTARY TABLES
# =============================================================================
def add_supp_table(df, out_png, title, footnote=None, **_):
    """Add a table to the combined Supplementary_Tables.docx / .xlsx (written at the end of main)."""
    name = os.path.splitext(os.path.basename(out_png))[0]
    if name in KEEP_TABLES:
        _register_table(name, df, title, footnote)


# =============================================================================
# DATA LOADING  (unit conversions applied here)
# =============================================================================
SAMPLE_SIZE_TRAITS = ["Total Root Length", "Rhizosheath Mass", "Rhizosheath C",
                      "RhizoM/Length", "Total Carbon", "TC/Length"]
PLANNED_REPS = 6


def _table_sample_sizes(species_data, output_dir):
    """Realized sample sizes (Table S2): mesocosms per species x genotype x soil x water regime, n per trait,
    the reason each derived trait is missing, and the exclusion log. Written as one Excel workbook."""
    per_g = []
    for sp in SPECIES_ORDER:
        if sp not in species_data:
            continue
        d = species_data[sp].copy()
        d["_treat"] = d["Moisture content"].map(_canon_treatment).map(
            {"Optimum": "Well watered", "Severe Drought": "Drought"})
        d["_soil"] = d["Soil type"].astype(str).str.strip()
        for (g, so, tr), x in d.groupby(["Genotype", "_soil", "_treat"]):
            row = {"Species": sp, "Genotype": g, "Soil": so, "Water regime": tr, "Mesocosms recorded": len(x)}
            for t in SAMPLE_SIZE_TRAITS:
                if t in x.columns:
                    row["n " + TRAIT_SHORT.get(t, t)] = int(pd.to_numeric(x[t], errors="coerce").notna().sum())
            L = pd.to_numeric(x.get("Total Root Length"), errors="coerce")
            C = pd.to_numeric(x.get("Rhizosheath C"), errors="coerce")
            row["No root scan"] = int(L.isna().sum())
            row["No C analysis"] = int(C.isna().sum())
            per_g.append(row)
    pg = pd.DataFrame(per_g)
    if pg.empty:
        return
    ncols = [c for c in pg.columns if c.startswith("n ") or c in ("Mesocosms recorded", "No root scan", "No C analysis")]
    summ = pg.groupby(["Species", "Soil", "Water regime"])[ncols].sum().reset_index()
    tot = pg[ncols].sum().to_frame("All mesocosms").T.reset_index(drop=True)
    _ss = summ.drop(columns=[c for c in ("No root scan", "No C analysis") if c in summ.columns]).copy()
    _ss = _ss.rename(columns={"Mesocosms recorded": "Mesocosms with data"})
    _ss["Water regime"] = pd.Categorical(_ss["Water regime"], ["Well watered", "Drought"], ordered=True)
    _ss["Species"] = pd.Categorical(_ss["Species"], SPECIES_ORDER, ordered=True)
    _ss = _ss.sort_values(["Species", "Soil", "Water regime"])
    _num = [c for c in _ss.columns if c not in ("Species", "Soil", "Water regime")]
    _tot = _ss.groupby("Water regime", observed=True)[_num].sum().reset_index()
    _tot.insert(0, "Species", "All species"); _tot.insert(1, "Soil", "Both soils")
    _all = _ss[_num].sum().to_frame().T; _all.insert(0, "Species", "All species"); _all.insert(1, "Soil", "Both soils")
    _all.insert(2, "Water regime", "Total")
    _ss = pd.concat([_ss.astype({"Species": str, "Water regime": str}),
                     _tot.astype({"Water regime": str}), _all], ignore_index=True)
    _n_geno = {sp: species_data[sp]["Genotype"].nunique() for sp in SPECIES_ORDER if sp in species_data}
    _register_table("Table_SampleSizes_PerGenotype", _ss,
                    "Number of mesocosms per species, soil and water regime for each trait",
                    f"Planned design: {PLANNED_REPS} mesocosms per genotype x soil x water regime ("
                    + ", ".join(f"{sp}: {n} genotypes" for sp, n in _n_geno.items())
                    + "). Each trait uses all mesocosms in which it, or all its components, was measured: RhizoM/L "
                    "requires root length and rhizosheath mass; total C requires rhizosheath mass and C; TC/L "
                    "requires all three. Numbers per genotype are given in the data file.")
    print(tot.to_string(index=False))
    exc = pd.DataFrame(EXCLUSION_LOG)
    if not exc.empty:
        print(exc.to_string(index=False))


def load_data():
    xl = pd.ExcelFile(INPUT_FILE, engine="openpyxl")
    raw = {}
    DATA_SHEETS = ["German Maize", "African Maize", "Soybean", "Cowpea"]   # ignore QC sheets (Issues, Unassigned)
    for sheet in [s for s in xl.sheet_names if s in DATA_SHEETS]:
        df = xl.parse(sheet)
        present = [c for c in COL_NAMES if c in df.columns]
        df_subset = df[present].copy()

        # ── Data-entry errors: missing labels / invalid genotype ──────────
        lab = df_subset[["Genotype", "Soil type", "Moisture content"]].astype(str).apply(lambda c: c.str.strip())
        no_label = (df_subset[["Genotype", "Soil type", "Moisture content"]].isna().any(axis=1)
                    | lab.isin(["", "nan", "None"]).any(axis=1))
        if no_label.any():
            print(f"  [Exclude] Sheet '{sheet}': {int(no_label.sum())} row(s) without genotype/soil/water-regime label removed")
            EXCLUSION_LOG.append({"Sheet": sheet, "Reason": "missing genotype, soil or water-regime label",
                                  "Genotype": "", "n rows": int(no_label.sum())})
            df_subset = df_subset[~no_label].copy()
        bad_g = df_subset["Genotype"].astype(str).str.strip().isin(EXCLUDE_GENOTYPES.get(sheet, []))
        if bad_g.any():
            print(f"  [Exclude] Sheet '{sheet}': {int(bad_g.sum())} row(s) with invalid genotype label removed")
            for g_, n_ in df_subset.loc[bad_g, "Genotype"].astype(str).value_counts().items():
                EXCLUSION_LOG.append({"Sheet": sheet, "Reason": "genotype label not in the design",
                                      "Genotype": g_, "n rows": int(n_)})
            df_subset = df_subset[~bad_g].copy()

        # ── UNIT CONVERSION (applied ONCE, here) ──────────────────────────
        # After this, everything downstream (ANOVA, tables, figures)
        # operates on:
        #   TRL          : m
        #   Root Dia     : mm  (unchanged)
        #   Rhizo Mass   : g   (unchanged)
        #   Total Carbon : g
        #   RhizoM/Length: g/m
        #   TC/Length    : g/m
        # Data check: rhizosheath mass <= 0 g is physically impossible / not a valid sample
        # (5 negative values around -5 g and 2 zeros in German maize). These mesocosms are removed entirely.
        if "Rhizosheath Mass" in df_subset.columns:
            bad = pd.to_numeric(df_subset["Rhizosheath Mass"], errors="coerce") <= 0
            if bad.any():
                print(f"  [Exclude] Sheet '{sheet}': {int(bad.sum())} mesocosm(s) with rhizosheath mass <= 0 g removed")
                EXCLUSION_LOG.append({"Sheet": sheet, "Reason": "rhizosheath mass <= 0 g",
                                      "Genotype": "; ".join(sorted(df_subset.loc[bad, "Genotype"].astype(str).unique())),
                                      "n rows": int(bad.sum())})
                df_subset = df_subset[~bad].copy()
        # Rule: rhizosheath C and N are used only for mesocosms with a valid rhizosheath dry mass
        # (C/N values of mesocosms without a valid mass are set to missing).
        if "Rhizosheath Mass" in df_subset.columns:
            no_mass = ~(pd.to_numeric(df_subset["Rhizosheath Mass"], errors="coerce") > 0)
            cn_cols = [c for c in ["Ct mgC/g", "Nt mgN/g", "Total Carbon", "Total Nitrogen"] if c in df_subset.columns]
            drop_cn = no_mass & df_subset[cn_cols].notna().any(axis=1)
            if drop_cn.any():
                print(f"  [Rule] Sheet '{sheet}': C/N set to missing for {int(drop_cn.sum())} mesocosm(s) without a valid rhizosheath mass")
                EXCLUSION_LOG.append({"Sheet": sheet, "Reason": "C/N not used: no valid rhizosheath mass",
                                      "Genotype": "", "n rows": int(drop_cn.sum())})
                df_subset.loc[no_mass, cn_cols] = np.nan
        print(f"  [Convert] Sheet '{sheet}': applying unit conversions")
        df_subset = apply_unit_conversions(df_subset)
        # rhizosheath C concentration as measured (mg C / g rhizosheath), compared to bulk soil in Fig. 4
        if "Ct mgC/g" in df_subset.columns:
            # rhizosheath C concentration as measured (mg C / g rhizosheath); compared to bulk soil in Fig. 4
            df_subset["Rhizosheath C"] = pd.to_numeric(df_subset["Ct mgC/g"], errors="coerce")
            # bulk-corrected concentration: mg C per g rhizosheath above the bulk soil of the same soil type
            df_subset["C excess"] = (df_subset["Rhizosheath C"]
                                     - df_subset["Soil type"].astype(str).str.strip().map(BULK_SOIL_CARBON_MGC_PER_G))
        raw[sheet] = df_subset

    german = raw["German Maize"].copy()
    african = raw["African Maize"].copy()
    german["Genotype"] = "German: " + german["Genotype"].astype(str)
    african["Genotype"] = "African: " + african["Genotype"].astype(str)
    maize = pd.concat([german, african], ignore_index=True)

    species_data = {"Maize": maize}
    if "Soybean" in raw:
        species_data["Soybean"] = raw["Soybean"]
    if "Cowpea" in raw:
        species_data["Cowpea"] = raw["Cowpea"]

    return maize, species_data


# =============================================================================
# COMBINED-SOIL BAR FIGURES (both soils side-by-side per trait) — generic engine
#
#  Per trait panel:   Sandy[g1,g2,...] | gap | Silt[g1,g2,...]
#    * Sandy bars are hatched so the two soils are easy to tell apart.
#    * Optional bracket + asterisks  -> within-soil comparison (only for 2 groups)
#    * CLD letters above each bar (the meaning/casing is decided by each caller).
#  Used by Fig. 4 (drought effect), Fig. 5 (species) and Figs S2 and S4.
# =============================================================================
DROUGHT_SOIL_ORDER = ["Sandy Loam", "Silt Loam"]   # Sandy first, then Silt (per request)
SANDY_HATCH = "///"


# Publication-size fonts shared across the bar figures.
# Font sizes for the bar figures.
PANEL_TITLE_FS = 14      # panel titles, e.g. "(A) Maize: TRL (m)"
SOIL_LABEL_FS  = 15      # x-axis soil labels (Sandy Loam / Silt Loam)
YTICK_FS       = 15      # y-axis numeric tick labels


def _legend(ax, handles, loc, fontsize):
    """Boxed legend used in all bar figures."""
    ax.legend(handles=handles, loc=loc, fontsize=fontsize, frameon=True, facecolor="white",
              edgecolor="#CCCCCC", framealpha=0.9, handletextpad=0.5, borderaxespad=0.4)


def _treat_handles():
    return [mpatches.Patch(facecolor=TREAT_COLORS[t], edgecolor="white", label=TREAT_DISPLAY[t])
            for t in ["Optimum", "Severe Drought"]]


def _soil_hatch_handles():
    """Legend handles explaining the Sandy(hatched) vs Silt(solid) convention."""
    return [
        mpatches.Patch(facecolor="#E2E2E2", edgecolor="#555555", hatch=SANDY_HATCH, label="Sandy Loam"),
        mpatches.Patch(facecolor="#E2E2E2", edgecolor="#555555", label="Silt Loam"),
    ]


def _mean_se_by_soil_group(df, traits, soils, group_col, groups):
    """Mean/SE per (soil, group) combination, for each trait."""
    combos = [(s, g) for s in soils for g in groups]
    means = {c: {} for c in combos}
    ses   = {c: {} for c in combos}
    for (s, g) in combos:
        sub = df[(df["Soil type"] == s) & (df[group_col] == g)]
        for t in traits:
            vals = pd.to_numeric(sub[t], errors="coerce").dropna().values
            if len(vals) == 0:
                means[(s, g)][t] = np.nan
                ses[(s, g)][t]   = np.nan
            else:
                raw = float(np.mean(vals))
                if t in CLAMP_ZERO_TRAITS and np.isfinite(raw) and raw < 0:
                    print(f"  [CLAMP] soil={s}, {group_col}={g} | {t}: raw mean {raw:.4g} < 0 -> floored to 0")
                means[(s, g)][t] = _clamp_mean(t, raw)
                ses[(s, g)][t]   = (float(np.std(vals, ddof=1) / np.sqrt(len(vals)))
                                    if len(vals) > 1 else 0.0)
    return means, ses


def _soil_cld(fits, fixed_cols, soils=None, upper=False):
    """
    CLD letters comparing SOILS while holding `fixed_cols` constant, per trait.
    Returns {trait: {soil: letter}}; upper-cased if `upper=True`.
    """
    if soils is None:
        soils = DROUGHT_SOIL_ORDER
    out = {}
    for t, fi in fits.items():
        cld = _cld_from_model_pairwise(
            fi, group_col="Soil", groups=list(soils),
            fixed_cols=dict(fixed_cols), alpha=0.05
        )
        if upper:
            cld = {k: (v.upper() if isinstance(v, str) else v) for k, v in cld.items()}
        out[t] = cld
    return out


def _combined_soil_bar_positions(n_groups, soils, gap=1.1):
    """Return (x_by_bar, cluster_centers, xlim) for n_groups per soil cluster.

    `gap` = extra space between the two soil clusters. Smaller -> clusters sit
    closer together (used by Fig. 4 to remove the large white gap)."""
    step = 1.0
    xby = {}
    centers = []
    span_cluster = (n_groups - 1) * step
    for c, soil in enumerate(soils):
        base = c * (span_cluster + step + gap)
        for i in range(n_groups):
            xby[(c, i)] = base + i * step
        centers.append(base + span_cluster / 2.0)
    last = max(xby.values())
    return xby, centers, (-0.7, last + 0.7)


def _panel_letter(ax, letter, fontsize=None):
    """Bold panel letter (A, B, C …) at the top-left, just outside the axes —
    Nature style. No masking box; nothing else sits there."""
    ax.text(-0.01, 1.035, letter, transform=ax.transAxes, ha="left", va="bottom",
            fontsize=(fontsize if fontsize else PANEL_TITLE_FS) + 1,
            fontweight="bold", color="#111111", zorder=10, clip_on=False)


def _draw_combined_soil_panel(ax, trait, within_groups, group_colors, means, ses, soils=None,
                              bracket_p_by_soil=None, letters_by_bar=None, headroom_frac=0.45,
                              title_fs=None, soil_label_fs=None, ytick_fs=None, annot_fs=None,
                              show_xtlabels=True, log_y=False, cluster_gap=1.1,
                              panel_letter=None, ylabel=None, col_header=None,
                              axis_fs=None, bulk_by_soil=None, bulk_p_by_bar=None):
    """
    One trait panel with both soils side by side (sandy loam bars hatched).
      within_groups     : the bars inside each soil cluster (water regimes or species)
      means/ses         : keyed by (soil, group)
      bracket_p_by_soil : {soil: {trait: p}} -> bracket + stars per soil (only with 2 groups)
      letters_by_bar    : {(soil, group): letter} for this trait
      bulk_by_soil      : dashed bulk-soil line per soil; bulk_p_by_bar: stars above bulk soil
    """
    if soils is None:
        soils = DROUGHT_SOIL_ORDER
    soil_label_fs = soil_label_fs if soil_label_fs is not None else SOIL_LABEL_FS
    ytick_fs      = ytick_fs      if ytick_fs      is not None else YTICK_FS
    annot_fs      = annot_fs      if annot_fs      is not None else FS_ANNOT
    axis_fs       = axis_fs       if axis_fs       is not None else (title_fs or FS_AXIS)
    n = len(within_groups)

    ax.set_facecolor("white")
    # Nature-style furniture: keep only the left + bottom spines; no grid.
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color("#333333")
    ax.spines["bottom"].set_color("#333333")
    ax.tick_params(axis="both", which="both", length=3.5, color="#333333")

    xby, centers, xlim = _combined_soil_bar_positions(n, soils, gap=cluster_gap)

    bar_records = []   # (x, soil, group, value, err, cluster_idx)
    for c, soil in enumerate(soils):
        for i, g in enumerate(within_groups):
            v = means.get((soil, g), {}).get(trait, np.nan)
            e = ses.get((soil, g), {}).get(trait, np.nan)
            bar_records.append((xby[(c, i)], soil, g, v, e, c))

    xs   = [b[0] for b in bar_records]
    vals = np.array([b[3] for b in bar_records], float)
    errs = np.array([b[4] for b in bar_records], float)
    cols = [group_colors[b[2]] for b in bar_records]
    width = 0.82 if n <= 2 else 0.86

    yerr = _yerr_nonneg(vals, errs)      # (2,N): zero bars -> no whisker; positive bars clipped at 0
    log_floor = None
    if log_y:
        finite_pos = vals[np.isfinite(vals) & (vals > 0)]
        log_floor = float(finite_pos.min() * 0.3) if finite_pos.size else 0.1
        # keep each lower whisker above the log floor so it renders on a log axis
        low = yerr[0].copy()
        for i, v in enumerate(vals):
            if np.isfinite(v):
                low[i] = min(low[i], max(v - log_floor, 0.0))
        yerr = np.vstack([low, yerr[1]])
    upper_arm = yerr[1]

    bars = ax.bar(xs, vals, width=width, color=cols, alpha=0.92,
                  edgecolor="#FFFFFF", linewidth=0.6, zorder=3,
                  yerr=yerr,
                  error_kw=dict(ecolor="#444444", capsize=2.5, capthick=0.9, lw=0.9, alpha=0.9))
    for patch, rec in zip(bars, bar_records):
        if rec[5] == 0:               # sandy loam cluster
            patch.set_hatch(SANDY_HATCH)

    # y-range (based on the ACTUAL drawn whiskers; lower arm never below 0)
    tops, bottoms = [], []
    for v, up in zip(vals, upper_arm):
        if np.isfinite(v):
            tops.append(max(v, 0.0) + up)
            bottoms.append(0.0)
    ymax, ymin = (max(tops), min(bottoms)) if tops else (1.0, 0.0)
    if ymin > 0:
        ymin = 0.0
    span = max(ymax - ymin, 1e-9)

    # Top of each bar = bar height + its (possibly zero) upper whisker.
    bar_top = [(max(b[3], 0.0) + up) if np.isfinite(b[3]) else ymin
               for b, up in zip(bar_records, upper_arm)]

    if log_y:
        ax.set_yscale("log")
        top_bt = max([bt for bt in bar_top if np.isfinite(bt) and bt > 0] or [1.0])
        top_factor = 5.0 if (bracket_p_by_soil is not None and n == 2) else 2.1
        ax.set_ylim(log_floor, top_bt * top_factor)
        lbl_pos = lambda y: max(y, log_floor) * 1.12          # multiplicative offset
    else:
        ax.set_ylim(ymin, ymax + headroom_frac * span)        # headroom for letters/brackets
        lbl_pos = lambda y: y + 0.04 * span

    # bulk-soil reference (dashed line per soil cluster) + '*' where the bar is above bulk soil
    star_shift = [0.0] * len(bar_records)
    if bulk_by_soil:
        for c, soil in enumerate(soils):
            bv = bulk_by_soil.get(soil, np.nan)
            if np.isfinite(bv):
                xc = [b[0] for b in bar_records if b[5] == c]
                ax.plot([min(xc) - 0.5, max(xc) + 0.5], [bv, bv], ls="--", color="#444444", lw=1.3, zorder=4)
    if bulk_p_by_bar:
        for k, (x, soil, g, v, e, c) in enumerate(bar_records):
            st = _stars((bulk_p_by_bar or {}).get((soil, g), np.nan))
            if st:
                ax.text(x, lbl_pos(bar_top[k]), st, ha="center", va="bottom", fontsize=annot_fs,
                        color="#111111", fontweight="bold", zorder=6)
                star_shift[k] = 0.17 * span

    # CLD letters above each bar
    if letters_by_bar:
        for k, (x, soil, g, v, e, c) in enumerate(bar_records):
            lab = letters_by_bar.get((soil, g), "")
            if lab:
                ax.text(x, lbl_pos(bar_top[k]) + star_shift[k], lab,
                        ha="center", va="bottom", fontsize=annot_fs,
                        color="#333333", fontweight="bold", zorder=6)

    # within-soil bracket + stars (only meaningful for 2 groups)
    if bracket_p_by_soil is not None and n == 2:
        for c, soil in enumerate(soils):
            ia, ib = 2 * c, 2 * c + 1
            st = _stars(bracket_p_by_soil.get(soil, {}).get(trait, np.nan))
            if not st:
                continue
            xa, xb = bar_records[ia][0], bar_records[ib][0]
            base = max(bar_top[ia], bar_top[ib])
            if log_y:
                # push the bracket well above the CLD letters (~1.12*bar_top)
                # and place the star JUST BELOW the horizontal line so it can
                # never spill past the top of the panel.
                b0 = max(base, log_floor) * 2.6
                ytop = b0 * 1.25
                drop, star_y, star_va = b0, ytop * 1.12, "bottom"
            else:
                ytop = base + 0.20 * span
                drop, star_y, star_va = ytop - 0.03 * span, ytop + 0.005 * span, "bottom"
            ax.plot([xa, xa, xb, xb], [drop, ytop, ytop, drop],
                    color="#666666", lw=0.9, zorder=5)
            ax.text(np.mean([xa, xb]), star_y, st,
                    ha="center", va=star_va, fontsize=annot_fs,
                    color="#C0392B", fontweight="bold", zorder=6)

    ax.set_xticks(centers)
    ax.set_xticklabels([soils[0], soils[1]] if show_xtlabels else ["", ""],
                       fontsize=soil_label_fs)

    if panel_letter is not None:
        _panel_letter(ax, panel_letter, fontsize=title_fs)
    if ylabel:
        ax.set_ylabel(ylabel, fontsize=axis_fs, labelpad=6)
    if col_header:
        ax.set_title(col_header, fontsize=axis_fs + 1, fontweight="bold",
                     color="#111111", pad=8)

    ax.tick_params(axis="y", labelsize=ytick_fs)
    ax.set_xlim(*xlim)


def draw_fig_drought_combined(species_data, global_fits, fig_num, output_dir, traits=None):
    """
    Fig. 4 (and Fig. S2): drought effect with both soils side by side (bars only).
    Layout: columns = species (Maize / Soybean / Cowpea), rows = the chosen
    ``traits`` (Fig. 4: TRL, rhizosheath mass, rhizosheath C, RhizoM/L, TC/L). Wider panels + tight cluster spacing so the two
    soils sit close together, filling the horizontal space with fatter bars.
    Panel titles sit INSIDE each panel; Sandy bars hatched; soil effect via
    UPPER/lower CLD. Extra headroom keeps the corner legends and significance
    brackets from overlapping the bars/letters.
    """
    soils  = DROUGHT_SOIL_ORDER
    treats = ["Optimum", "Severe Drought"]
    F_SOIL, F_YTICK, F_ANNOT, F_TITLE = 19, 19, 18, 18

    plot_traits = list(traits) if traits is not None else list(TRAITS)
    species_present = [sp for sp in SPECIES_ORDER]          # columns
    ncol = len(species_present)
    nrow = len(plot_traits)

    # Wider panels + smaller inter-column gap; soil x-labels only on the bottom
    # row -> more vertical room per panel. cluster_gap tightens each soil pair.
    # slightly more top room for the column headers on the first row
    fig = plt.figure(figsize=(5.7 * ncol + 0.8, 3.7 * nrow + 0.5), facecolor="white")
    gs = fig.add_gridspec(nrow, ncol, left=0.075, right=0.995, top=0.955,
                          bottom=0.06, wspace=0.22, hspace=0.16)

    # precompute per-species means / CLD once (over the FULL trait set so the
    # total<->per-length zero-pair enforcement is unaffected by the split)
    per_sp = {}
    for sp in species_present:
        df = _ensure_numeric(species_data[sp].copy(), TRAITS)
        df["_treat"] = df["Moisture content"].map(_canon_treatment)
        df_full = df[df["_treat"].isin(treats) & df["Soil type"].isin(SOILS)].copy()
        means, ses = _mean_se_by_soil_group(df_full, TRAITS, soils, "_treat", treats)
        per_sp[sp] = {
            "means": means, "ses": ses,
            "bracket": {s: _get_drought_simple_pvals(global_fits, s, sp) for s in soils},
            "cld_opt": _soil_cld(global_fits, {"Treat": "Optimum", "Cultivar": sp}, soils=soils, upper=True),
            "cld_drt": _soil_cld(global_fits, {"Treat": "Severe Drought", "Cultivar": sp}, soils=soils, upper=False),
        }

    # rhizosheath C vs bulk soil: one-sided one-sample t-test of mesocosms against the bulk-soil
    # value of that soil, Holm-adjusted across all species x soil x water-regime bars
    bulk_p = {}
    if CONC_TRAIT in plot_traits:
        keys, raw_p = [], []
        for sp in species_present:
            if sp not in species_data:
                continue
            dsp = species_data[sp].copy()
            dsp["_treat"] = dsp["Moisture content"].map(_canon_treatment)
            for s in soils:
                for tr in treats:
                    v = pd.to_numeric(dsp.loc[(dsp["Soil type"] == s) & (dsp["_treat"] == tr), CONC_TRAIT],
                                      errors="coerce").dropna().to_numpy(float)
                    if v.size >= 3:
                        keys.append((sp, s, tr))
                        raw_p.append(float(stats.ttest_1samp(v, BULK_SOIL_CARBON_MGC_PER_G[s],
                                                             alternative="greater").pvalue))
        adj = _holm_adjust(raw_p) if raw_p else []
        bulk_p = dict(zip(keys, adj))

    axgrid = {}
    panel_i = 0
    for r, trait in enumerate(plot_traits):
        for c, sp in enumerate(species_present):
            ax = fig.add_subplot(gs[r, c]); axgrid[(r, c)] = ax
            letter = chr(65 + panel_i)                       # uppercase A, B, C…
            col_header = sp if r == 0 else None              # species header on top row
            ylabel = TRAIT_YLABEL.get(trait, trait) if c == 0 else None  # trait on left col
            d = per_sp[sp]
            letters_by_bar = {}
            for s in soils:
                letters_by_bar[(s, "Optimum")]        = d["cld_opt"].get(trait, {}).get(s, "")
                letters_by_bar[(s, "Severe Drought")] = d["cld_drt"].get(trait, {}).get(s, "")
            _draw_combined_soil_panel(
                ax, trait, treats, TREAT_COLORS, d["means"], d["ses"], soils=soils,
                bracket_p_by_soil=d["bracket"], letters_by_bar=letters_by_bar,
                title_fs=F_TITLE, axis_fs=F_TITLE,
                panel_letter=letter, ylabel=ylabel, col_header=col_header,
                soil_label_fs=F_SOIL, ytick_fs=F_YTICK, annot_fs=F_ANNOT,
                show_xtlabels=(r == nrow - 1),          # soil labels only on bottom row
                cluster_gap=0.55,
                headroom_frac=(0.9 if trait == CONC_TRAIT else 0.58),   # room for star + letter
                log_y=False,
                bulk_by_soil=(BULK_SOIL_CARBON_MGC_PER_G if trait == CONC_TRAIT else None),
                bulk_p_by_bar=({(s, tr): bulk_p.get((sp, s, tr), np.nan) for s in soils for tr in treats}
                               if trait == CONC_TRAIT else None),
            )
            panel_i += 1

    # legends: water regimes in the first panel, soils in the last panel of the top row
    _legend(axgrid[(0, 0)], _treat_handles(), "upper right", F_ANNOT - 1)
    _legend(axgrid[(0, ncol - 1)], _soil_hatch_handles(), "upper right", F_ANNOT - 1)
    if CONC_TRAIT in plot_traits:                     # bulk-soil key in the C-concentration row (maize panel)
        rc = plot_traits.index(CONC_TRAIT)
        if (rc, 0) in axgrid:
            axgrid[(rc, 0)].legend(handles=[
                mlines.Line2D([], [], ls="--", color="#444444", lw=1.3, label="Bulk soil"),
                mlines.Line2D([], [], ls="none", marker="$*$", ms=11, color="#111111", label="> bulk soil (Holm)")],
                loc="upper left", fontsize=F_ANNOT - 4, frameon=True, facecolor="white",
                edgecolor="#CCCCCC", framealpha=0.9, handletextpad=0.4, borderaxespad=0.3)

    fname = f"Figure{fig_num}_DroughtEffect_Combined_Bars.png"
    out = os.path.join(output_dir, fname)
    fig.savefig(out, dpi=220, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"  [Saved] {fname}")
    return out


def draw_fig_drought_combined_subset(species_data, fits, traits, fname, output_dir,
                                     fig_num=None, title_fs=None):
    """
    Drought figure for an arbitrary trait subset (used by Fig. S4
    nitrogen traits). Rows = species (Maize/Soybean/Cowpea),
    columns = the chosen traits. Both soils combined per panel, well-watered vs
    drought bars (Sandy hatched), within-soil drought brackets, UPPER/lower soil
    CLD letters. Matches the visual style of draw_fig_drought_combined: large
    fonts, inside panel titles, tight soil clusters, extra headroom, and log
    y-axes for carbon/nitrogen totals + per-length ratios (via LOG_Y_TRAITS).

    Legend: split into the top-row corners when there are >=2
    columns; a single bottom-centre key when there is only one column.
    """
    soils  = DROUGHT_SOIL_ORDER
    treats = ["Optimum", "Severe Drought"]
    ncols  = max(1, len(traits))
    nrows  = len(SPECIES_ORDER)
    F_SOIL, F_YTICK, F_ANNOT, F_TITLE = 19, 19, 18, 18
    tfs = title_fs if title_fs is not None else F_TITLE

    bottom = 0.045
    fig = plt.figure(figsize=(5.4 * ncols + 0.8, 3.7 * nrows + 0.5), facecolor="white")
    gs = fig.add_gridspec(nrows, ncols, left=0.085, right=0.995, top=0.945,
                          bottom=bottom, wspace=0.22, hspace=0.16)

    axgrid = {}
    panel_i = 0
    for r, species in enumerate(SPECIES_ORDER):
        df = _ensure_numeric(species_data[species].copy(), traits)
        df["_treat"] = df["Moisture content"].map(_canon_treatment)
        df_full = df[df["_treat"].isin(treats) & df["Soil type"].isin(SOILS)].copy()
        means, ses = _mean_se_by_soil_group(df_full, traits, soils, "_treat", treats)
        bracket_p_by_soil = {s: _get_drought_simple_pvals(fits, s, species) for s in soils}
        cld_opt = _soil_cld(fits, {"Treat": "Optimum", "Cultivar": species}, soils=soils, upper=True)
        cld_drt = _soil_cld(fits, {"Treat": "Severe Drought", "Cultivar": species}, soils=soils, upper=False)

        for idx, trait in enumerate(traits):
            ax = fig.add_subplot(gs[r, idx]); axgrid[(r, idx)] = ax
            letter = chr(65 + panel_i)                                    # A, B, C…
            col_header = TRAIT_YLABEL.get(trait, trait) if r == 0 else None   # trait on top
            ylabel = species if idx == 0 else None                        # species on left
            letters_by_bar = {}
            for s in soils:
                letters_by_bar[(s, "Optimum")]        = cld_opt.get(trait, {}).get(s, "")
                letters_by_bar[(s, "Severe Drought")] = cld_drt.get(trait, {}).get(s, "")
            _draw_combined_soil_panel(
                ax, trait, treats, TREAT_COLORS, means, ses, soils=soils,
                bracket_p_by_soil=bracket_p_by_soil, letters_by_bar=letters_by_bar,
                title_fs=tfs, axis_fs=tfs,
                panel_letter=letter, ylabel=ylabel, col_header=col_header,
                soil_label_fs=F_SOIL, ytick_fs=F_YTICK, annot_fs=F_ANNOT,
                show_xtlabels=(r == nrows - 1),          # soil labels only on bottom row
                cluster_gap=0.55, headroom_frac=0.58,    # tighter clusters, more top room
                log_y=(trait in LOG_Y_TRAITS),           # carbon + nitrogen on log scale
            )
            panel_i += 1

    _legend(axgrid[(0, 0)], _treat_handles(), "upper right", F_ANNOT - 1)
    _legend(axgrid[(0, ncols - 1)], _soil_hatch_handles(), "upper right", F_ANNOT - 1)

    out = os.path.join(output_dir, fname)
    fig.savefig(out, dpi=220, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"  [Saved] {fname}")
    return out


def _generate_extra_drought_fold_table(species_data, extra_fits, traits_subset):
    """Fold-change: Drought vs Optimum, per species × soil."""
    rows = []
    for sp in SPECIES_ORDER:
        if sp not in species_data:
            continue
        df = _ensure_numeric(species_data[sp].copy(), traits_subset)
        df["_treat"] = df["Moisture content"].map(_canon_treatment)
        df = df[df["_treat"].isin(["Optimum", "Severe Drought"])
                & df["Soil type"].isin(SOILS)].copy()

        for soil in SOILS:
            sub = df[df["Soil type"] == soil]
            for t in traits_subset:
                if t not in sub.columns:
                    continue
                opt_vals = pd.to_numeric(sub[sub["_treat"] == "Optimum"][t],
                                         errors="coerce").dropna()
                drt_vals = pd.to_numeric(sub[sub["_treat"] == "Severe Drought"][t],
                                         errors="coerce").dropna()
                mean_opt = _clamp_mean(t, float(opt_vals.mean())) if len(opt_vals) > 0 else np.nan
                mean_drt = _clamp_mean(t, float(drt_vals.mean())) if len(drt_vals) > 0 else np.nan
                se_opt = (float(opt_vals.std(ddof=1) / np.sqrt(len(opt_vals)))
                          if len(opt_vals) > 1 else np.nan)
                se_drt = (float(drt_vals.std(ddof=1) / np.sqrt(len(drt_vals)))
                          if len(drt_vals) > 1 else np.nan)
                ratio = (mean_drt / mean_opt
                         if (np.isfinite(mean_opt) and mean_opt != 0) else np.nan)
                delta = (mean_drt - mean_opt
                         if all(map(np.isfinite, [mean_opt, mean_drt])) else np.nan)
                pct = (ratio - 1) * 100 if np.isfinite(ratio) else np.nan
                p = _contrast_p(
                    extra_fits.get(t),
                    {"Treat": "Optimum",        "Soil": soil, "Cultivar": sp},
                    {"Treat": "Severe Drought", "Soil": soil, "Cultivar": sp},
                )
                rows.append({
                    "Species": sp, "Soil": soil, "Trait": TRAIT_SHORT.get(t, t),
                    "Mean_Opt": mean_opt, "SE_Opt": se_opt,
                    "Mean_Drt": mean_drt, "SE_Drt": se_drt,
                    "Ratio_Drt/Opt": ratio, "Δ(Drt-Opt)": delta,
                    "%Change": pct, "p_value": p, "Stars": _stars(p),
                })
    return pd.DataFrame(rows)


def draw_fig_cultivar_combined(species_data, global_fits, fig_num, output_dir, traits=None):
    """
    Cultivar comparison bars, DROUGHT only. One panel per trait in a single row
    (columns = the chosen ``traits``); within each panel: both soils, three
    cultivars (Maize / Soybean / Cowpea). Sandy bars hatched; cultivar CLD
    letters come from the global model. Fig. 5 shows TRL, RhizoM/L, rhizosheath C and TC/L.
    """
    soils     = DROUGHT_SOIL_ORDER
    plot_traits = list(traits) if traits is not None else list(TRAITS)

    # -- Cultivar data (drought, all species pooled) --
    frames = []
    for sp in SPECIES_ORDER:
        if sp not in species_data:
            continue
        df = _ensure_numeric(species_data[sp].copy(), TRAITS)
        df["_treat"] = df["Moisture content"].map(_canon_treatment)
        df["_Species"] = sp
        df = df[(df["_treat"] == "Severe Drought") & df["Soil type"].isin(SOILS)].copy()
        # each trait uses all mesocosms measured for it (same mesocosms as Fig. 4 and the tables);
        # so that the means in Fig. 5 agree with Fig. 4 and the text
        if not df.empty:
            frames.append(df)
    crop_df = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()

    # means over the FULL trait set so the total<->per-length zero-pair
    # enforcement is unaffected by the split
    cult_means, cult_ses = _mean_se_by_soil_group(crop_df, TRAITS, soils, "_Species", SPECIES_ORDER)
    cld_sandy = _get_cultivar_cld_from_global_model(global_fits, "Sandy Loam", SPECIES_ORDER)
    cld_silt  = _get_cultivar_cld_from_global_model(global_fits, "Silt Loam", SPECIES_ORDER)

    # -- Figure: one clean row of panels; legend split into the top-right
    #    corners of the first two panels. --
    F_SOIL, F_YTICK, F_ANNOT, F_TITLE = 19, 19, 18, 18
    ncol = len(plot_traits)
    fig = plt.figure(figsize=(5.3 * ncol + 0.8, 5.8), facecolor="white")
    gs = fig.add_gridspec(1, ncol, left=0.075, right=0.99, top=0.93, bottom=0.11,
                          wspace=0.26)

    panel_axes = []
    for idx, trait in enumerate(plot_traits):
        ax = fig.add_subplot(gs[0, idx]); panel_axes.append(ax)
        letters_by_bar = {}
        for sp in SPECIES_ORDER:
            up = cld_sandy.get(trait, {}).get(sp, "")
            lo = cld_silt.get(trait, {}).get(sp, "")
            letters_by_bar[("Sandy Loam", sp)] = up.upper() if isinstance(up, str) else up
            letters_by_bar[("Silt Loam", sp)]  = lo
        _draw_combined_soil_panel(
            ax, trait, SPECIES_ORDER, SPECIES_COLORS, cult_means, cult_ses,
            soils=soils, letters_by_bar=letters_by_bar, panel_letter=chr(65 + idx),
            ylabel=TRAIT_YLABEL.get(trait, trait),
            headroom_frac=(0.6 if trait == CONC_TRAIT else 0.34), title_fs=F_TITLE, axis_fs=F_TITLE,
            soil_label_fs=F_SOIL, ytick_fs=F_YTICK, annot_fs=F_ANNOT,
            log_y=(trait in CARBON_LOG_TRAITS and trait != CONC_TRAIT),     # carbon params on log scale
            bulk_by_soil=(BULK_SOIL_CARBON_MGC_PER_G if trait == CONC_TRAIT else None),
        )
        if trait == CONC_TRAIT:
            ax.legend(handles=[mlines.Line2D([], [], ls="--", color="#444444", lw=1.3, label="Bulk soil")],
                      loc="upper left", fontsize=F_ANNOT - 3, frameon=True, facecolor="white",
                      edgecolor="#CCCCCC", framealpha=0.9, borderaxespad=0.3)

    # legends: species in panel A, soils in panel B
    sp_handles = [mpatches.Patch(facecolor=SPECIES_COLORS[sp], edgecolor="white", label=sp) for sp in SPECIES_ORDER]
    _legend(panel_axes[0], sp_handles, "upper right", F_ANNOT - 1)
    _legend(panel_axes[1], _soil_hatch_handles(), "upper left", F_ANNOT - 1)

    fname = f"Figure{fig_num}_Cultivar_Combined_Bars.png"
    out = os.path.join(output_dir, fname)
    fig.savefig(out, dpi=220, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"  [Saved] {fname}")
    return out


def _save_extra_fold_table(df, out_png_path, title, footnote,
                            id_cols, numeric_fmt_cols, ratio_fmt_cols):
    """Format numeric columns for display and add the table to the supplementary file."""
    if df is None or df.empty:
        return
    disp = df.copy()
    for col in numeric_fmt_cols:
        if col in disp.columns:
            disp[col] = disp[col].apply(
                lambda x: _fmt_f(x, 3) if (isinstance(x, (int, float)) and np.isfinite(x)) else ""
            )
    for col in ratio_fmt_cols:
        if col in disp.columns:
            disp[col] = disp[col].apply(
                lambda x: _fmt_f(x, 2) if (isinstance(x, (int, float)) and np.isfinite(x)) else ""
            )
    # p-value columns -> formatted p
    for col in disp.columns:
        if col == "p_value" or col.startswith("p_"):
            disp[col] = disp[col].apply(
                lambda x: _fmt_p(x) if isinstance(x, (int, float)) else x
            )
    add_supp_table(disp, out_png_path, title=title, footnote=footnote,
                         font_size=10, id_cols=id_cols)





def _drought_species_soil_xy(species_data, species, soil, x_trait, y_trait):
    """Finite (x, y) arrays for one species x soil, DROUGHT treatment only."""
    if species not in species_data:
        return np.array([]), np.array([])
    df = _ensure_numeric(species_data[species].copy(), [x_trait, y_trait])
    df["_treat"] = df["Moisture content"].map(_canon_treatment)
    df = df[(df["_treat"] == "Severe Drought") & (df["Soil type"] == soil)]
    xy = df[[x_trait, y_trait]].apply(pd.to_numeric, errors="coerce").dropna()
    return xy[x_trait].to_numpy(float), xy[y_trait].to_numpy(float)


# =============================================================================
# SUPPLEMENTARY FIG S3 — TC/L vs RhizoM/L, and the corrected C concentration vs RhizoM/L
#
#   TC/L = (rhizosheath C - bulk C) x RhizoM/L, so log TC/L = log C_conc + log RhizoM/L.
#   Row 1 (log-log): if the C concentration were constant, TC/L would rise with slope b = 1
#     (grey dashed reference). b > 1 means that C concentration ROSE with RhizoM/L, i.e. the
#     relationship is more than the shared mass and length terms; p tests H0: b = 1 (not b = 0).
#   Row 2 (linear): the corrected C concentration itself vs RhizoM/L; the two share no terms.
#   Legumes, drought only, one OLS line per soil.
# =============================================================================
def draw_fig_s3_tcl_and_conc(species_data, fname, output_dir, species=("Soybean", "Cowpea")):
    species = [sp for sp in species if sp in species_data]
    fig, axes = plt.subplots(2, len(species), figsize=(5.4 * len(species), 9.6), facecolor="white")
    axes = np.atleast_2d(axes)
    rows = []
    for j, sp in enumerate(species):
        mk = SPECIES_MARKERS.get(sp, "o")
        for i, (ytr, loglog) in enumerate([("TC/Length", True), ("C excess", False)]):
            ax = axes[i, j]; k = 0
            for soil in DROUGHT_SOIL_ORDER:
                col = SOIL_COLORS.get(soil, "#555555")
                x, y = _drought_species_soil_xy(species_data, sp, soil, "RhizoM/Length", ytr)
                n_all = x.size
                if loglog:
                    keep = (x > 0) & (y > 0); x, y = x[keep], y[keep]
                if x.size < 3:
                    continue
                ax.scatter(x, y, s=42, facecolor=col, edgecolor="white", lw=0.6, alpha=0.85, marker=mk, zorder=3)
                xx, yy = (np.log10(x), np.log10(y)) if loglog else (x, y)
                lr = stats.linregress(xx, yy); n = xx.size
                xs = np.linspace(xx.min(), xx.max(), 50)
                if loglog:
                    ax.plot(10 ** xs, 10 ** (lr.intercept + lr.slope * xs), color=col, lw=2.2, zorder=4)
                    # reference: slope 1 through the group mean = constant C concentration
                    ax.plot(10 ** xs, 10 ** (yy.mean() + (xs - xx.mean())), color=col, lw=1.2, ls="--", zorder=2)
                    q = stats.t.ppf(0.975, n - 2)
                    lo, hi = lr.slope - q * lr.stderr, lr.slope + q * lr.stderr
                    p1 = float(2 * stats.t.sf(abs((lr.slope - 1) / lr.stderr), n - 2))
                    txt = f"{SOIL_SHORT.get(soil, soil)}: b={lr.slope:.2f} [{lo:.2f}, {hi:.2f}], p(b=1)={_fmt_p(p1)}"
                    rows.append({"Species": sp, "Soil": soil, "y": "TC/L", "space": "log-log", "n": n,
                                 "n dropped (<=0)": n_all - n, "slope b": lr.slope, "CI low": lo, "CI high": hi,
                                 "R2": lr.rvalue ** 2, "p (b=0)": lr.pvalue, "p (b=1)": p1})
                else:
                    ax.plot(xs, lr.intercept + lr.slope * xs, color=col, lw=2.2, zorder=4)
                    txt = f"{SOIL_SHORT.get(soil, soil)}: r={lr.rvalue:+.2f}, R²={lr.rvalue**2:.2f}, p={_fmt_p(lr.pvalue)}"
                    q = stats.t.ppf(0.975, n - 2)
                    rows.append({"Species": sp, "Soil": soil, "y": "C above bulk", "space": "linear", "n": n,
                                 "n dropped (<=0)": 0, "slope b": lr.slope,
                                 "CI low": lr.slope - q * lr.stderr, "CI high": lr.slope + q * lr.stderr,
                                 "R2": lr.rvalue ** 2, "r": lr.rvalue, "p (b=0)": lr.pvalue, "p (b=1)": np.nan})
                ax.text(0.03, 0.975 - k * 0.075, txt, transform=ax.transAxes, ha="left", va="top",
                        fontsize=9, color=col, fontweight="bold", zorder=6); k += 1
            if loglog:
                ax.set_xscale("log"); ax.set_yscale("log")
                from matplotlib.ticker import NullFormatter, LogFormatterMathtext
                for axis in (ax.xaxis, ax.yaxis):          # label decades only (no overlapping minor labels)
                    axis.set_major_formatter(LogFormatterMathtext()); axis.set_minor_formatter(NullFormatter())
                ax.set_ylabel("TC/L (mg m$^{-1}$)" if j == 0 else "", fontsize=FS_AXIS)
            else:
                ax.axhline(0, color="#777777", lw=1.2, ls="--", zorder=2)
                ax.set_ylabel("Rhizosheath C above bulk soil (mg g$^{-1}$)" if j == 0 else "", fontsize=FS_AXIS)
            ax.set_xlabel("RhizoM/L (g m$^{-1}$)", fontsize=FS_AXIS)
            ax.text(-0.01, 1.03, chr(65 + i * len(species) + j), transform=ax.transAxes, ha="left", va="bottom",
                    fontsize=FS_TITLE + 1, fontweight="bold")
            ax.text(0.07, 1.035, sp, transform=ax.transAxes, ha="left", va="bottom", fontsize=FS_TITLE, color="#333333")
            ax.tick_params(labelsize=FS_TICK)
            ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    handles = [mlines.Line2D([], [], color=SOIL_COLORS[s], marker="o", ms=7, lw=2.2, label=s) for s in DROUGHT_SOIL_ORDER]
    handles.append(mlines.Line2D([], [], color="#777777", lw=1.2, ls="--", label="b = 1 (constant C concentration)"))
    axes[0, -1].legend(handles=handles, loc="lower right", fontsize=10, frameon=True, edgecolor="#DDDDDD")
    fig.tight_layout()
    out = os.path.join(output_dir, fname)
    fig.savefig(out, dpi=220, bbox_inches="tight", facecolor="white"); plt.close(fig)
    print(f"  [Saved] {fname}")
    try:
        R = pd.DataFrame(rows)
        def _f(v, d=2):
            return "" if v is None or (isinstance(v, float) and not np.isfinite(v)) else f"{v:.{d}f}".replace("-", "\u2212")
        def _pp(v):
            return "" if v is None or (isinstance(v, float) and not np.isfinite(v)) else ("< 0.001" if v < 0.001 else f"{v:.3f}")
        disp = pd.DataFrame({
            "Species": R["Species"], "Soil": R["Soil"],
            "Relationship": np.where(R["y"] == "TC/L", "log TC/L vs log RhizoM/L", "C enrichment vs RhizoM/L"),
            "n": R["n"].astype(int),
            "Slope b (95% CI)": [f"{_f(b)} ({_f(l)} to {_f(h)})" if pd.notna(l) else _f(b, 3)
                                 for b, l, h in zip(R["slope b"], R["CI low"], R["CI high"])],
            "R\u00b2": R["R2"].map(lambda v: _f(v)), "P (b = 0)": R["p (b=0)"].map(_pp),
            "P (b = 1)": R["p (b=1)"].map(_pp)})
        _register_table("Table_FigS3_Regressions", disp,
                        "Table S[ ]. Regressions shown in Supplementary Fig. S3 (legumes, drought)",
                        "TC/L vs RhizoM/L fitted on log10-transformed values (mesocosms with TC/L <= 0 excluded); a slope of "
                        "1 indicates constant rhizosheath C per unit rhizosheath mass. C enrichment (rhizosheath C "
                        "above bulk soil) vs RhizoM/L fitted on linear scales with all mesocosms.")
    except Exception as e:
        print(f"  [WARN] Fig S3 regression table not registered: {e}")
    return out


def _table_pca_weighting(output_dir):
    """Compare the pooled PCA with the PCA in which each species has equal weight (Table S3)."""
    a, b = PCA_FITS.get("TRL_RhizoMperL_TCperL"), PCA_FITS.get("EqualSpeciesWeight")
    if a is None or b is None:
        return
    names = ["TRL", "RhizoM/L", "TC/L"]
    rows = []
    for k, pc in enumerate(["PC1", "PC2"]):
        for i, t in enumerate(names):
            rows.append({"Axis": pc, "Trait": t, "Loading, pooled": a["pca"]["Vt"][k, i],
                         "Loading, equal species weight": b["pca"]["Vt"][k, i]})
        rows.append({"Axis": pc, "Trait": "Variance explained (%)", "Loading, pooled": 100 * a["pca"]["evr"][k],
                     "Loading, equal species weight": 100 * b["pca"]["evr"][k]})
    tab = pd.DataFrame(rows)
    X = a["df"][a["log_traits"]].values
    sa, sb = a["pca"]["transform"](X), b["pca"]["transform"](X)
    cong = [float(abs(a["pca"]["Vt"][k] @ b["pca"]["Vt"][k])) for k in range(2)]
    rs = [float(np.corrcoef(sa[:, k], sb[:, k])[0, 1]) for k in range(2)]
    note = pd.DataFrame({"Measure": ["Congruence of loadings PC1 (|cos|)", "Congruence of loadings PC2 (|cos|)",
                                     "Correlation of mesocosm scores PC1", "Correlation of mesocosm scores PC2"],
                         "Value": cong + rs})
    _register_table("Table_PCA_Loadings", tab.round(3),
                    "Table S[ ]. PCA loadings and variance explained (log10-transformed, z-scored TRL, RhizoM/L, TC/L)",
                    f"Pooled PCA across all mesocosms (n = {len(X)}) and the same PCA with equal total weight per species. "
                    f"Congruence of loadings: PC1 {cong[0]:.3f}, PC2 {cong[1]:.3f}; correlation of mesocosm scores: "
                    f"PC1 {rs[0]:.3f}, PC2 {rs[1]:.3f}.")
    print(tab.round(3).to_string(index=False)); print(note.round(3).to_string(index=False))


# =============================================================================
def _section(title):
    """Print a step banner so the console log reads step by step."""
    print("\n" + "=" * 84)
    print(title)
    print("=" * 84)


def _print_diagnostics(label, fits, traits):
    """One-line model diagnostic per trait (transform, normality, BP, method)."""
    print(f"\n  Model diagnostics — {label}:")
    for t in traits:
        fi = fits.get(t)
        if fi is None:
            print(f"    {TRAIT_SHORT.get(t, t):12s}: FAILED TO FIT")
            continue
        d = fi["diag"]
        print(f"    {TRAIT_SHORT.get(t, t):12s}: transform={fi['transform']:12s} "
              f"p(norm)={_fmt_p(d['p_norm']):>8s} p(BP)={_fmt_p(d['p_hetero']):>8s} "
              f"assump={'OK' if d['assumptions_met'] else 'FAIL':>5s} method={fi['method']}"
              + ("  " + "  ".join(f"{k}: SD={fi['fit'].sd[k]:.3g} p={_fmt_p(fi['fit'].lrt_p[k])}"
                                   for k in RANDOM_TERMS)))



def _contrast_ci(fit_info, row_a, row_b):
    """(estimate b - a, low, high, p) of a contrast on the analysis scale, 95% CI."""
    fit = fit_info["fit"]
    new = pd.DataFrame([row_a, row_b])
    for c, cats in {"Treat": ["Optimum", "Severe Drought"], "Soil": ["Silt Loam", "Sandy Loam"],
                    "Cultivar": SPECIES_ORDER}.items():
        new[c] = pd.Categorical(new[c], categories=cats, ordered=True)
    dm = np.asarray(build_design_matrices([fit.model.data.design_info], new, return_type="dataframe")[0], float)
    r = fit.t_test(dm[1] - dm[0])
    est, se = float(np.squeeze(r.effect)), float(np.squeeze(r.sd))
    q = stats.t.ppf(0.975, fit.ddf)
    return est, est - q * se, est + q * se, float(np.squeeze(r.pvalue))


def _table_legume_vs_maize(fits, traits, name="Table_LegumesVsMaize_DroughtEffect"):
    """Planned contrast (a priori hypothesis): is the drought effect larger in the legumes than in maize?
    Drought effect per species = mean over both soils of (drought - well watered) on the analysis scale.
    Contrast = mean(soybean, cowpea) - maize; t-test with df = genotypes - species - 1 (same as all contrasts)."""
    rows = []
    for t in traits:
        fi = fits.get(t)
        if fi is None:
            continue
        fit = fi["fit"]
        def dm(tr, so, sp):
            new = pd.DataFrame([{"Treat": tr, "Soil": so, "Cultivar": sp}])
            for c, cats in {"Treat": ["Optimum", "Severe Drought"], "Soil": ["Silt Loam", "Sandy Loam"],
                            "Cultivar": SPECIES_ORDER}.items():
                new[c] = pd.Categorical(new[c], categories=cats, ordered=True)
            return np.asarray(build_design_matrices([fit.model.data.design_info], new,
                                                    return_type="dataframe")[0], float)[0]
        L_sp = {sp: 0.5 * sum(dm("Severe Drought", so, sp) - dm("Optimum", so, sp)
                              for so in ["Sandy Loam", "Silt Loam"]) for sp in SPECIES_ORDER}
        q = stats.t.ppf(0.975, fit.ddf)
        def test(L):
            r = fit.t_test(L)
            est, se = float(np.squeeze(r.effect)), float(np.squeeze(r.sd))
            return est, est - q * se, est + q * se, float(np.squeeze(r.pvalue))
        row = {"Trait": TRAIT_SHORT.get(t, t)}
        for sp in SPECIES_ORDER:
            row[f"Drought effect {sp}"] = test(L_sp[sp])[0]
        est, lo, hi, p = test(0.5 * (L_sp["Soybean"] + L_sp["Cowpea"]) - L_sp["Maize"])
        row.update({"Legumes - Maize": est, "95% CI low": lo, "95% CI high": hi,
                    "p (two-sided)": p, "Stars": _stars(p)})
        # level under drought (position): legumes vs maize, averaged over soils
        D_sp = {sp: 0.5 * sum(dm("Severe Drought", so, sp) for so in ["Sandy Loam", "Silt Loam"])
                for sp in SPECIES_ORDER}
        est2, lo2, hi2, p2 = test(0.5 * (D_sp["Soybean"] + D_sp["Cowpea"]) - D_sp["Maize"])
        row.update({"Under drought: Legumes - Maize": est2, "UD 95% CI low": lo2, "UD 95% CI high": hi2,
                    "UD p (two-sided)": p2, "UD Stars": _stars(p2)})
        rows.append(row)
    df = pd.DataFrame(rows)
    if df.empty:
        return
    disp = df.copy()
    for c in [c for c in disp.columns if c.startswith("Drought") or c.startswith("Legumes") or c.startswith("Under") or "CI" in c]:
        disp[c] = disp[c].apply(lambda x: _fmt_f(x, 3))
    for c in ["p (two-sided)", "UD p (two-sided)"]:
        disp[c] = disp[c].apply(_fmt_p)
    add_supp_table(
        disp, os.path.join(OUTPUT_DIR, name + ".png"),
        title="Planned contrast: drought effect in legumes vs maize (mixed model, 95% CI)",
        footnote=("Drought effect = drought minus well watered on the analysis (transformed) scale, averaged over "
                  "both soils, from the global mixed model (genotype nested in species random). Legumes - Maize = "
                  "mean drought effect of soybean and cowpea minus that of maize; t-test with the model's "
                  "containment df. 'Under drought: Legumes - Maize' = mean of soybean and cowpea minus maize under "
                  "drought (averaged over soils), i.e. the position under drought."),
        font_size=10, id_cols=["Trait"])
    print(df.round(3).to_string(index=False))


def _table_contrasts_ci(species_data, fits, traits, name, kind):
    """kind='drought': drought vs well watered within species x soil.
       kind='soil'   : silt vs sandy loam under drought within species."""
    rows = []
    for t in traits:
        fi = fits.get(t)
        if fi is None:
            continue
        for sp in SPECIES_ORDER:
            d = _ensure_numeric(species_data[sp].copy(), [t])
            d["_treat"] = d["Moisture content"].map(_canon_treatment)
            groups = ([("Optimum", s, "Severe Drought", s) for s in ["Sandy Loam", "Silt Loam"]] if kind == "drought"
                      else [("Severe Drought", "Sandy Loam", "Severe Drought", "Silt Loam")])
            for ta, sa, tb, sb in groups:
                va = pd.to_numeric(d[(d["_treat"] == ta) & (d["Soil type"] == sa)][t], errors="coerce").dropna()
                vb = pd.to_numeric(d[(d["_treat"] == tb) & (d["Soil type"] == sb)][t], errors="coerce").dropna()
                ma, mb = _clamp_mean(t, va.mean()), _clamp_mean(t, vb.mean())
                est, lo, hi, p = _contrast_ci(fi, {"Treat": ta, "Soil": sa, "Cultivar": sp},
                                              {"Treat": tb, "Soil": sb, "Cultivar": sp})
                row = {"Trait": TRAIT_SHORT.get(t, t), "Species": sp}
                if kind == "drought":
                    row.update({"Soil": sa, "Mean WW": ma, "Mean Drought": mb})
                else:
                    row.update({"Mean Sandy": ma, "Mean Silt": mb})
                row.update({"%Diff": (mb / ma - 1) * 100 if ma > 0 else np.nan,
                            "Contrast (model scale)": est, "95% CI low": lo, "95% CI high": hi,
                            "p_value": p, "Stars": _stars(p)})
                rows.append(row)
    df = pd.DataFrame(rows)
    disp = df.copy()
    for c in [c for c in disp.columns if c.startswith("Mean") or c.startswith("Contrast") or "CI" in c]:
        disp[c] = disp[c].apply(lambda x: _fmt_f(x, 3) if np.isfinite(x) else "")
    disp["%Diff"] = disp["%Diff"].apply(lambda x: _fmt_f(x, 1) if np.isfinite(x) else "")
    disp["p_value"] = disp["p_value"].apply(_fmt_p)
    what = ("Drought vs well watered within each species x soil" if kind == "drought"
            else "Silt loam vs sandy loam under drought within each species")
    add_supp_table(
        disp, os.path.join(OUTPUT_DIR, name + ".png"), title=what + " (mixed model, 95% CI)",
        footnote=("Contrasts from the global mixed model (genotype nested in species random); estimate and 95% CI on "
                  "the analysis (transformed) scale, t-test with df = genotypes - species. Means and %Diff on the "
                  "original scale (negative bulk-corrected means shown as 0). %Diff = " +
                  ("drought vs well watered." if kind == "drought" else "silt vs sandy loam.")),
        font_size=10, id_cols=["Trait", "Species"])


def _table_global_anova(global_fits):
    df = _generate_anova_table(global_fits)
    if df.empty:
        return
    add_supp_table(
        df, os.path.join(OUTPUT_DIR, "Table_Global_ANOVA.png"),
        title="Mixed model: Treatment × Soil × Species (fixed) + Genotype(Species) (random)",
        footnote=("Linear mixed model: Treatment × Soil × Species (fixed) with genotype nested in species as random effect (random genotype intercept, genotype × treatment and genotype × soil; REML). Fixed terms: Wald F-tests under sum-to-zero coding, denominator df = number of "
                  "genotypes − number of species; cell = p-value, significance, approximate η²p = F·df1/(F·df1+df2). "
                  "Maize origin (African vs European) is an additional fixed effect within maize: Origin (Maize) = "
                  "difference between African and European maize (estimate Afr−Eur on the analysis scale), "
                  "Origin×Treat = difference in drought response, Origin×Soil = difference in soil response, "
                  "Origin×Treat×Soil = three-way interaction; species effects use the mean of both maize groups. "
                  "Random terms (genotypes nested in species, and in origin for maize): Genotype(Sp) = genotypes differ in level; "
                  "G×Treat(Sp) = genotypes differ in drought response; G×Soil(Sp) = genotypes differ in soil response; "
                  "SD on the analysis (transformed) scale, p from likelihood-ratio tests (ML, 50:50 χ² boundary mixture). "
                  "Transform chosen by cascade none→log1p→sqrt→boxcox→yeojohnson on the mixed model itself; "
                  "p(norm) Shapiro-Wilk and p(BP) Breusch-Pagan on its conditional residuals. "
                  "Units: TRL [m], Rhizo Mass [g], Total C [mg], RhizoM/L [g/m], TC/L [mg/m]."),
        font_size=12, id_cols=["Trait"])


def _table_soilspecies_drought_anova(global_fits):
    df = _generate_soil_species_drought_anova_table(global_fits)
    if df.empty:
        return
    add_supp_table(
        df, os.path.join(OUTPUT_DIR, "Table_SoilSpecies_Drought_ANOVA.png"),
        title="Soil × Species under drought (derived from the global mixed model)",
        footnote=("Simple-effect Wald F-tests at Treatment = Drought, derived from the fitted mixed model "
                  "(genotype nested in species random; NOT a separate refit). Denominator df = genotypes − species. "
                  "Each term cell: p-value, significance, approximate η²p = (F·df1)/(F·df1+df2). Units: TRL [m], Rhizo Mass [g], Total C [mg], RhizoM/L [g/m], TC/L [mg/m]."),
        font_size=12, id_cols=["Trait"])


def _table_cultivar_comparison(species_data, global_fits):
    df = _generate_cultivar_comparison_table(species_data, global_fits, OUTPUT_DIR)
    if df.empty:
        return
    disp = df.copy()
    for sp in SPECIES_ORDER:
        for pfx in ["Mean_", "SE_"]:
            col = f"{pfx}{sp}"
            if col in disp.columns:
                disp[col] = disp[col].apply(lambda x: _fmt_f(x, 3) if np.isfinite(x) else "")
    for col in disp.columns:
        if col.startswith("p_"):
            disp[col] = disp[col].apply(lambda x: _fmt_p(x) if isinstance(x, (int, float)) else x)
    add_supp_table(
        disp, os.path.join(OUTPUT_DIR, "Table_CultivarComparison.png"),
        title="Cultivar Comparison: Maize vs Soybean vs Cowpea under Drought (per soil, trait)",
        footnote="Pairwise P values from simple-effect contrasts of the mixed model under drought within each soil "
                 "(genotype nested within species, random), Holm-adjusted across the three species pairs within each soil "
                 "and trait. Units: TRL [m], Rhizo Mass [g], Total C [mg], RhizoM/L [g/m], TC/L [mg/m].",
        font_size=10, id_cols=["Soil", "Trait"])


def _table_nitrogen_drought(species_data, extra_fits, n_traits):
    tbl = _generate_extra_drought_fold_table(species_data, extra_fits, n_traits)
    _save_extra_fold_table(
        tbl,
        os.path.join(OUTPUT_DIR, "Table_FoldChanges_Nitrogen_Drought.png"),
        title="Fold Changes — Nitrogen: Drought vs Optimum",
        footnote="Simple-effect contrasts from the mixed model (Drought vs Optimum within species×soil; "
                 "genotype nested in species random). Units: Total N [mg], TN/L [mg/m], C:N [g/g].",
        id_cols=["Species", "Soil"],
        numeric_fmt_cols=["Mean_Opt", "SE_Opt", "Mean_Drt", "SE_Drt", "Δ(Drt-Opt)"],
        ratio_fmt_cols=["Ratio_Drt/Opt", "%Change"])


# =============================================================================
# FIG. 3 and FIG. S1 — PCA of TRL, RhizoM/L and TC/L (all mesocosms), per soil and water regime
#   Traits are log10-transformed (shifted so the minimum is 1) and z-scored; one PCA for all
#   mesocosms, so all panels share the same axes. Species clouds = 1.5-SD covariance ellipses.
# =============================================================================
def _simple_pca(X):
    """PCA on z-scored columns via SVD. Returns mean/std, PC axes (Vt), the
    explained-variance ratio, and a transform() that projects new rows."""
    X = np.asarray(X, float)
    mu = np.nanmean(X, axis=0)
    sd = np.nanstd(X, axis=0, ddof=1)
    sd = np.where(sd > 0, sd, 1.0)
    Z = (X - mu) / sd
    Z = Z[np.all(np.isfinite(Z), axis=1)]
    U, S, Vt = np.linalg.svd(Z, full_matrices=False)
    var = S ** 2
    evr = var / var.sum() if var.sum() > 0 else np.full(var.shape, np.nan)

    def transform(Xnew):
        Xnew = np.asarray(Xnew, float)
        Zn = (Xnew - mu) / sd
        return Zn @ Vt.T

    return {"mu": mu, "sd": sd, "Vt": Vt, "evr": evr, "transform": transform}


def _weighted_pca(X, w, align_to=None):
    """PCA with observation weights (equal species weighting). Weighted mean, SD and covariance;
    each species receives the same total weight. Signs aligned to `align_to` (an unweighted fit)."""
    X = np.asarray(X, float); w = np.asarray(w, float)
    ok = np.all(np.isfinite(X), axis=1); X, w = X[ok], w[ok]; w = w / w.sum()
    mu = (w[:, None] * X).sum(0)
    sd = np.sqrt((w[:, None] * (X - mu) ** 2).sum(0)); sd = np.where(sd > 0, sd, 1.0)
    Z = (X - mu) / sd
    C = (Z * w[:, None]).T @ Z
    ev, vec = np.linalg.eigh(C); order = np.argsort(ev)[::-1]
    ev, Vt = ev[order], vec[:, order].T
    if align_to is not None:
        for k in range(Vt.shape[0]):
            if Vt[k] @ align_to["Vt"][k] < 0:
                Vt[k] = -Vt[k]
    evr = ev / ev.sum()

    def transform(Xnew):
        return ((np.asarray(Xnew, float) - mu) / sd) @ Vt.T

    return {"mu": mu, "sd": sd, "Vt": Vt, "evr": evr, "transform": transform}


PCA_FITS = {}   # fname_suffix -> fitted PCA (for the weighting comparison table)


def _add_log_cols(df, traits):
    """Add log10-transformed copies of `traits` (columns '<trait>__log').
    Uses a per-column shift so non-positive values (e.g. bulk-corrected TC/L
    that can dip <=0) stay defined; the transform is monotonic, so it only
    compresses the heavy right tail that otherwise lets a few large TC/L values
    dominate PC1. Returns (df_with_log_cols, log_trait_names)."""
    df = df.copy()
    log_traits = []
    for t in traits:
        col = t + "__log"
        x = pd.to_numeric(df[t], errors="coerce").astype(float).to_numpy()
        fin = x[np.isfinite(x)]
        mn = float(fin.min()) if fin.size else 0.0
        shift = (1.0 - mn) if mn < 1.0 else 0.0   # make the smallest value -> 1
        df[col] = np.log10(x + shift)
        log_traits.append(col)
    return df, log_traits


def _pca_long_df(species_data, traits):
    """Replicate-level long frame: species, soil, treat, genotype + the traits.
    Keeps only Optimum/Drought rows on the two study soils with finite traits."""
    rows = []
    for sp in SPECIES_ORDER:
        if sp not in species_data:
            continue
        df = _ensure_numeric(species_data[sp].copy(), traits)
        df["_treat"] = df["Moisture content"].map(_canon_treatment)
        for _, r in df.iterrows():
            if r["_treat"] not in ("Optimum", "Severe Drought"):
                continue
            if r["Soil type"] not in SOILS:
                continue
            vals = [pd.to_numeric(r.get(t), errors="coerce") for t in traits]
            if any(pd.isna(v) for v in vals):
                continue
            rows.append({"species": sp, "soil": r["Soil type"], "treat": r["_treat"],
                         "genotype": str(r.get("Genotype")),
                         **{t: float(v) for t, v in zip(traits, vals)}})
    return pd.DataFrame(rows)


def _density_cloud(ax, xy, color, xlim, ylim, nstd=1.5):
    """Per-species density 'cloud' = a filled covariance ellipse at +/- nstd
    standard deviations (default 1.5). Only the FIRST TWO PCs are used -- the
    score matrix has one column per trait (3 traits -> 3 PCs), so it must be
    sliced or the 2x2 covariance maths breaks. A tiny ridge is added to the
    covariance so near-collinear groups still get a (thin) ellipse."""
    xy = np.asarray(xy, float)
    if xy.ndim != 2 or xy.shape[1] < 2:
        return
    xy = xy[:, :2]                                # <- PC1/PC2 only
    xy = xy[np.all(np.isfinite(xy), axis=1)]
    if xy.shape[0] < 3:
        return
    try:
        mu = xy.mean(axis=0)
        cov = np.cov(xy.T)
        # regularise: floor tiny/zero variance so eigenvalues stay positive
        span = max(xlim[1] - xlim[0], ylim[1] - ylim[0], 1e-6)
        ridge = (0.01 * span) ** 2
        cov = cov + np.eye(2) * ridge
        vals, vecs = np.linalg.eigh(cov)
        order = vals.argsort()[::-1]
        vals, vecs = np.clip(vals[order], ridge, None), vecs[:, order]
        ang = np.degrees(np.arctan2(vecs[1, 0], vecs[0, 0]))
        w, h = 2 * nstd * np.sqrt(vals)
        ell = mpatches.Ellipse(mu, w, h, angle=ang, facecolor=color, alpha=0.10,
                               edgecolor=color, lw=1.7, zorder=1)
        ax.add_patch(ell)
    except Exception as e:                        # never fail silently again
        print(f"  [WARN] density cloud not drawn: {type(e).__name__}: {e}")


# Biplot arrow labels: trait + what it represents functionally.
PCA_ARROW_LABEL = {
    "Total Root Length": "TRL (Size)",
    "RhizoM/Length":     "RhizoM/L (Contact)",
    "TC/Length":         "TC/L",
    "C excess":          "Rhizosheath C",
    "Rhizosheath Mass":  "RhizoM",
    "Total Carbon":      "Total C",
}

# Small vertical nudges (in PC2 data units) for labels that would otherwise sit
# on top of a group-mean symbol. RhizoM/L is pushed down to clear the Cowpea
# mean in the drought panels.
PCA_LABEL_DY = {
    "RhizoM/Length": -0.5,
}


def _biplot_arrows(ax, pca, traits, xlim, ylim, label_offsets=None):
    """Trait loadings as arrows from the origin. Arrows are kept short and the
    labels are pushed out beyond each tip (aligned away from the centre) so they
    don't collide with the group-mean symbols sitting near the origin.
    label_offsets: optional {trait: (dx, dy)} in data units to move a specific
    label per panel (overrides the default PCA_LABEL_DY vertical nudge)."""
    Vt = pca["Vt"]                      # rows = PCs, cols = features
    rng = min(xlim[1] - xlim[0], ylim[1] - ylim[0])
    scale = 0.30 * rng                  # shorter: stay out of the data core
    for j, t in enumerate(traits):
        vx, vy = Vt[0, j] * scale, Vt[1, j] * scale
        ax.annotate("", xy=(vx, vy), xytext=(0, 0),
                    arrowprops=dict(arrowstyle="-|>", color="#222222", lw=1.5,
                                    shrinkA=0, shrinkB=0),
                    zorder=6)
        lx, ly = vx * 1.30, vy * 1.30   # label sits clear of the arrowhead
        if label_offsets and t in label_offsets:
            dx, dy = label_offsets[t]    # per-panel override
        else:
            dx, dy = 0.0, PCA_LABEL_DY.get(t, 0.0)
        lx += dx; ly += dy               # nudge specific labels off group means
        # keep labels inside the axes, clear of the tick band at the edges
        xm, ym = 0.05 * (xlim[1] - xlim[0]), 0.09 * (ylim[1] - ylim[0])
        lx = min(max(lx, xlim[0] + xm), xlim[1] - xm)
        ly = min(max(ly, ylim[0] + ym), ylim[1] - ym)
        ha = "left" if vx > 0.02 * rng else ("right" if vx < -0.02 * rng else "center")
        va = "bottom" if vy > 0 else "top"
        ax.text(lx, ly, PCA_ARROW_LABEL.get(t, TRAIT_SHORT.get(t, t)),
                ha=ha, va=va, fontsize=13.5, fontweight="bold", color="#222222",
                zorder=7, clip_on=False,
                bbox=dict(boxstyle="round,pad=0.16", fc="white", ec="none", alpha=0.80))


def _drought_ratio_df(species_data):
    """Drought mesocosms relative to well-watered plants of the same genotype and soil.
    Each drought mesocosm is divided by the well-watered geometric mean of its genotype x soil
    (root length and rhizosheath mass), so values < 1 mean a decrease under drought."""
    traits = ["Total Root Length", "Rhizosheath Mass"]
    d = _pca_long_df(species_data, traits)
    d = d[(d[traits[0]] > 0) & (d[traits[1]] > 0)].copy()
    d["lL"], d["lM"] = np.log10(d[traits[0]]), np.log10(d[traits[1]])
    ww = d[d["treat"] == "Optimum"].groupby(["species", "soil", "genotype"])[["lL", "lM"]].mean()
    dr = d[d["treat"] == "Severe Drought"].join(ww, on=["species", "soil", "genotype"], rsuffix="_ww")
    dr = dr.dropna(subset=["lL_ww", "lM_ww"])
    dr["rL"], dr["rM"] = dr["lL"] - dr["lL_ww"], dr["lM"] - dr["lM_ww"]   # log10(D / WW)
    return dr


def _draw_ratio_panel(ax, dr, soil, F, F_YTICK):
    """Rhizosheath mass vs root length under drought, both relative to well watered (D / WW, log axes).
    Dotted line: mass unchanged. Dash-dotted line: root length unchanged. Dashed 1:1 line: rhizosheath mass per root length unchanged;
    shaded area above it: higher rhizosheath mass per root length under drought.
    Small symbols: mesocosms; ellipses: 1 SD; large symbols: species means (genotype-averaged)."""
    lo, hi = 0.03, 3.5
    ax.fill_between([lo, hi], [lo, hi], [hi, hi], color="#F1F4F8", zorder=0)
    ax.plot([lo, hi], [lo, hi], "--", color="#333333", lw=1.2)
    ax.axhline(1, ls=":", color="#333333", lw=1.3)                    # rhizosheath mass unchanged
    ax.axvline(1, ls="-.", color="#8C8C8C", lw=1.2)                   # root length unchanged
    ax.text(1.06, 0.06, "length unchanged", rotation=90, fontsize=F - 6, color="#6E6E6E", va="bottom")
    ax.text(0.07, 0.06, "1:1", color="#333333", fontsize=F - 5)
    ax.text(2.9, 1.07, "mass unchanged", fontsize=F - 6, ha="right", color="#333333")
    t = np.linspace(0, 2 * np.pi, 200)
    for sp in SPECIES_ORDER:
        q = dr[(dr["species"] == sp) & (dr["soil"] == soil)]
        if len(q) < 3:
            continue
        c = SPECIES_COLORS[sp]
        X = np.c_[q["rL"], q["rM"]]
        w, v = np.linalg.eigh(np.cov(X.T))                       # 1-SD ellipse in log space
        E = X.mean(0)[:, None] + v @ np.diag(np.sqrt(np.clip(w, 0, None))) @ np.vstack([np.cos(t), np.sin(t)])
        ax.fill(10 ** E[0], 10 ** E[1], color=c, alpha=0.13, lw=0, zorder=1)
        ax.plot(10 ** E[0], 10 ** E[1], color=c, alpha=0.35, lw=1, zorder=1)
        ax.scatter(10 ** q["rL"], 10 ** q["rM"], marker=SPECIES_MARKERS[sp], s=40, facecolor="none",
                   edgecolor=c, alpha=0.5, lw=1, zorder=2)
        mu = q.groupby("genotype")[["rL", "rM"]].mean().mean().to_numpy()
        ax.scatter(10 ** mu[0], 10 ** mu[1], marker=SPECIES_MARKERS[sp], s=210, facecolor=c,
                   edgecolor="black", linewidth=1.5, zorder=7)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(lo, 3); ax.set_ylim(0.05, hi)
    ax.set_xticks([0.05, 0.1, 0.2, 0.5, 1, 2]); ax.set_xticklabels(["0.05", "0.1", "0.2", "0.5", "1", "2"])
    ax.set_yticks([0.1, 0.2, 0.5, 1, 2]); ax.set_yticklabels(["0.1", "0.2", "0.5", "1", "2"])
    ax.xaxis.set_minor_formatter(mticker.NullFormatter()); ax.yaxis.set_minor_formatter(mticker.NullFormatter())
    ax.set_ylabel("Rhizosheath mass, D / WW", fontsize=F, labelpad=6)
    ax.tick_params(labelsize=F_YTICK - 2, color="#333333")


def draw_fig_pca_biplots(species_data, fig_num, output_dir,
                         traits=("Total Root Length", "RhizoM/Length", "TC/Length"),
                         fname_suffix="TRL_RhizoMperL_TCperL",
                         species_weighted=False, align_to=None, add_ratio_col=False):
    traits = list(traits)
    long_df = _pca_long_df(species_data, traits)
    if long_df.empty:
        print("  [WARN] PCA: no data; skipped.")
        return None

    # Log-transform the traits before PCA so a few large TC/L values don't
    # dominate PC1 (this is what was crushing the clouds into a line).
    long_df, log_traits = _add_log_cols(long_df, traits)
    pca_raw = _simple_pca(long_df[log_traits].values)
    if species_weighted:                  # each species gets the same total weight
        n_sp = long_df["species"].map(long_df["species"].value_counts()).to_numpy(float)
        pca_raw = _weighted_pca(long_df[log_traits].values, 1.0 / n_sp, align_to=align_to or pca_raw)
    PCA_FITS[fname_suffix] = {"pca": pca_raw, "df": long_df, "log_traits": log_traits}
    raw_scores_all = pca_raw["transform"](long_df[log_traits].values)

    # Fixed axis limits for the PCA panels: x = -4..8, y = -2..4. Same scale on
    # every PCA panel so they are directly comparable.
    PCA_XLIM = (-4.0, 8.0)
    PCA_YLIM = (-2.0, 4.0)

    n_out = int(np.sum((raw_scores_all[:, 0] < PCA_XLIM[0]) | (raw_scores_all[:, 0] > PCA_XLIM[1]) |
                       (raw_scores_all[:, 1] < PCA_YLIM[0]) | (raw_scores_all[:, 1] > PCA_YLIM[1])))
    if n_out:
        print(f"  [WARN] PCA: {n_out} point(s) fall outside the fixed "
              f"x={PCA_XLIM} / y={PCA_YLIM} PCA window and are not shown.")

    soils = DROUGHT_SOIL_ORDER          # Sandy top, Silt bottom
    pca_cols = [("Well watered", "Optimum"), ("Drought", "Severe Drought")]
    ncols = 3 if add_ratio_col else 2      # Fig. 3: third column = drought effect on mass vs root length
    F_SOIL, F_YTICK, F = 19, 16, 18        # soil labels, tick labels, other text
    dr = _drought_ratio_df(species_data) if add_ratio_col else None

    fig = plt.figure(figsize=(18.6 if add_ratio_col else 12.0, 12.2), facecolor="white")
    gs = fig.add_gridspec(2, ncols, left=0.08 if add_ratio_col else 0.12,
                          right=0.985, top=0.905, bottom=0.085,
                          wspace=0.34, hspace=0.30)

    axgrid = {}
    panel_i = 0
    for r, soil in enumerate(soils):
        for c in range(ncols):
            ax = fig.add_subplot(gs[r, c]); axgrid[(r, c)] = ax
            ax.spines["top"].set_visible(False)
            ax.spines["right"].set_visible(False)
            ax.spines["left"].set_color("#333333")
            ax.spines["bottom"].set_color("#333333")

            if c == 2:                     # drought effect panel (C, F)
                _draw_ratio_panel(ax, dr, soil, F, F_YTICK)
                if r == 1:
                    ax.set_xlabel("Total root length, D / WW", fontsize=F)
                if r == 0:
                    ax.set_title("Drought / well watered", fontsize=F + 1, fontweight="bold", color="#111111", pad=8)
                _panel_letter(ax, chr(65 + panel_i), fontsize=F)
                panel_i += 1
                continue

            hdr, treat = pca_cols[c]
            sub = long_df[(long_df["soil"] == soil) & (long_df["treat"] == treat)]
            ax.axhline(0, color="#E2E2E2", lw=0.8, zorder=0)
            ax.axvline(0, color="#E2E2E2", lw=0.8, zorder=0)
            for sp in SPECIES_ORDER:
                ss = sub[sub["species"] == sp]
                if ss.empty:
                    continue
                sc = pca_raw["transform"](ss[log_traits].values)
                _density_cloud(ax, sc, SPECIES_COLORS[sp], PCA_XLIM, PCA_YLIM)
                ax.scatter(sc[:, 0], sc[:, 1], s=55, facecolor="none",
                           edgecolor=SPECIES_COLORS[sp], linewidths=1.1,
                           alpha=0.30, marker=SPECIES_MARKERS[sp], zorder=2)
                mx, my = float(np.nanmean(sc[:, 0])), float(np.nanmean(sc[:, 1]))
                ax.scatter(mx, my, marker=SPECIES_MARKERS[sp], s=210,
                           facecolor=SPECIES_COLORS[sp], edgecolor="black",
                           linewidth=1.5, zorder=7)
            # move the RhizoM/L label so it does not cover the cowpea mean
            rm_off = {("Sandy Loam", "Optimum"):        (0.0, -0.5),
                      ("Sandy Loam", "Severe Drought"): (1.4, -0.35),
                      ("Silt Loam",  "Optimum"):        (1.4, -0.35),
                      ("Silt Loam",  "Severe Drought"): (0.0, -0.5)}
            loff = {"RhizoM/Length": rm_off.get((soil, treat), (0.0, -0.5))}
            _biplot_arrows(ax, pca_raw, traits, PCA_XLIM, PCA_YLIM,
                           label_offsets=loff)
            ax.set_xlim(*PCA_XLIM); ax.set_ylim(*PCA_YLIM)
            evr = pca_raw["evr"] * 100
            if r == 1:
                ax.set_xlabel(f"PC1 ({evr[0]:.0f}%)", fontsize=F)
            if c == 0:
                ax.set_ylabel(f"PC2 ({evr[1]:.0f}%)", fontsize=F, labelpad=6)
                ax.text(-0.24, 0.5, soil, transform=ax.transAxes, rotation=90,
                        ha="center", va="center", fontsize=F_SOIL,
                        fontweight="bold", color="#111111")
            if r == 0:
                ax.set_title(hdr, fontsize=F + 1, fontweight="bold",
                             color="#111111", pad=8)
            ax.tick_params(labelsize=F_YTICK, color="#333333")
            _panel_letter(ax, chr(65 + panel_i), fontsize=F)
            panel_i += 1

    handles = [mlines.Line2D([], [], color=SPECIES_COLORS[sp], marker=SPECIES_MARKERS[sp],
                             ms=9, ls="none", markeredgecolor="white", label=sp)
               for sp in SPECIES_ORDER]
    handles.append(mlines.Line2D([], [], color="#888888", marker="o", ms=13, ls="none",
                                 markeredgecolor="black", markeredgewidth=1.5,
                                 label="Species mean (large symbol)"))
    leg_ax = axgrid.get((0, 0))
    if leg_ax is not None:
        leg_ax.legend(handles=handles, loc="upper right", fontsize=F - 4,
                      frameon=True, facecolor="white", edgecolor="#CCCCCC",
                      framealpha=0.95, handletextpad=0.5, borderaxespad=0.5,
                      labelspacing=0.4)

    fname = f"Figure{fig_num}_PCA_{fname_suffix}.png"
    out = os.path.join(output_dir, fname)
    fig.savefig(out, dpi=220, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"  [Saved] {fname}")
    return out





def main():
    if not os.path.exists(INPUT_FILE):
        raise FileNotFoundError(
            f"Data.xlsx was not found in {DATA_DIR}. "
            "Put the Excel file in the same folder as this script and run it again.")
    print(f"  Input : {INPUT_FILE}")
    print(f"  Output: {OUTPUT_DIR}")

    # ---------------------------------------------------------------------
    # STEP 1. Load the data
    #   one Excel file, four sheets (European maize, African maize, soybean, cowpea);
    #   unit conversion, bulk-soil C/N correction and the derived ratios are done in load_data()
    # ---------------------------------------------------------------------
    _section("STEP 1. Load data")
    _, species_data = load_data()
    _table_sample_sizes(species_data, OUTPUT_DIR)                       # Table S2
    print(f"  Species loaded: {list(species_data.keys())}")
    global_crop_df = build_global_crop_df(species_data)
    print(f"  Combined analysis frame: {global_crop_df.shape[0]} rows")

    # ---------------------------------------------------------------------
    # STEP 2. Fit one linear mixed model per trait
    #   Y ~ Water regime x Soil x Species (fixed) + genotype within species (random),
    #   with genotype x water regime and genotype x soil; origin within maize (fixed)
    # ---------------------------------------------------------------------
    _section("STEP 2. Fit mixed models")
    levels = {"Treat": ["Optimum", "Severe Drought"],
              "Soil":  ["Silt Loam", "Sandy Loam"],
              "Cultivar": ["Maize", "Soybean", "Cowpea"]}
    global_fits = _fit_trait_models_with_diagnostics(global_crop_df, TRAITS, FORMULA_GLOBAL, levels)
    _print_diagnostics("root / rhizosphere traits", global_fits, TRAITS)

    n_traits_present = [t for t in EXTRA_TRAITS_N if t in global_crop_df.columns]   # rhizosheath N
    n_fits = {}
    if n_traits_present:
        n_fits = _fit_trait_models_with_diagnostics(global_crop_df, n_traits_present, FORMULA_GLOBAL, levels)
        _print_diagnostics("nitrogen traits", n_fits, n_traits_present)

    # ---------------------------------------------------------------------
    # STEP 3. Supplementary tables (collected and written to one Word and one Excel file in step 6)
    # ---------------------------------------------------------------------
    _section("STEP 3. Tables")
    _table_global_anova(global_fits)                                                         # Table S4
    _table_legume_vs_maize(global_fits, ["Total Root Length", "RhizoM/Length", "Rhizosheath Mass",
                                         "Total Carbon", "TC/Length", "Rhizosheath C", "C excess"])  # Table S5
    _table_contrasts_ci(species_data, global_fits, TRAITS, "Table_DroughtContrasts_CI", "drought")     # Table S6
    _table_soilspecies_drought_anova(global_fits)                                            # Table S7
    _table_contrasts_ci(species_data, global_fits, TRAITS, "Table_SoilContrasts_Drought_CI", "soil")   # Table S8
    _table_cultivar_comparison(species_data, global_fits)                                    # Table S9
    if n_traits_present:
        _table_nitrogen_drought(species_data, n_fits, n_traits_present)                      # Table S11

    # ---------------------------------------------------------------------
    # STEP 4. Main figures
    # ---------------------------------------------------------------------
    _section("STEP 4. Main figures")
    print("\nFig. 3  PCA of TRL, RhizoM/L and TC/L (well watered / drought, per soil)"
          "\n        + drought effect on rhizosheath mass vs root length (D / WW)")
    f3 = draw_fig_pca_biplots(species_data, 3, OUTPUT_DIR,
                              traits=("Total Root Length", "RhizoM/Length", "TC/Length"),
                              fname_suffix="TRL_RhizoMperL_TCperL", add_ratio_col=True)
    print("\nFig. 4  Drought effect within each species and soil")
    f4 = draw_fig_drought_combined(species_data, global_fits, "4", OUTPUT_DIR, traits=FIG1_TRAITS)
    print("\nFig. 5  Species comparison under drought")
    f5 = draw_fig_cultivar_combined(species_data, global_fits, "5", OUTPUT_DIR,
                                    traits=["Total Root Length", "RhizoM/Length", "Rhizosheath C", "TC/Length"])

    # ---------------------------------------------------------------------
    # STEP 5. Supplementary figures and their tables
    # ---------------------------------------------------------------------
    _section("STEP 5. Supplementary figures")
    print("\nFig. S1  PCA with equal weight for each species + loadings (Table S3)")
    fS1 = draw_fig_pca_biplots(species_data, "S1", OUTPUT_DIR,
                               traits=("Total Root Length", "RhizoM/Length", "TC/Length"),
                               fname_suffix="EqualSpeciesWeight", species_weighted=True,
                               align_to=PCA_FITS["TRL_RhizoMperL_TCperL"]["pca"])
    _table_pca_weighting(OUTPUT_DIR)
    print("\nFig. S2  Total rhizosheath C")
    fS2 = draw_fig_drought_combined(species_data, global_fits, "S2", OUTPUT_DIR, traits=FIGS_CARBON_TRAITS)
    # TC/L = C enrichment x RhizoM/L shares terms with RhizoM/L; C enrichment does not.
    # Top row: TC/L vs RhizoM/L (log-log, slope tested against 1); bottom row: C enrichment vs RhizoM/L.
    print("\nFig. S3  TC/L and C enrichment vs RhizoM/L (legumes, drought; Table S10)")
    fS3 = draw_fig_s3_tcl_and_conc(species_data, "FigureS3_TCperL_and_Cconc_vs_RhizoMperL.png", OUTPUT_DIR)
    fS4 = None
    if n_traits_present:
        print("\nFig. S4  Rhizosheath N")
        fS4 = draw_fig_drought_combined_subset(species_data, n_fits, n_traits_present,
                                               fname="FigureS4_Nitrogen_Drought.png",
                                               output_dir=OUTPUT_DIR, fig_num="S4")

    # ---------------------------------------------------------------------
    # STEP 6. All supplementary tables in one editable Word and Excel file
    # ---------------------------------------------------------------------
    _section("STEP 6. Supplementary tables (Word + Excel)")
    _write_supplementary_tables(OUTPUT_DIR)

    _section("Done")
    for p in [f3, f4, f5, fS1, fS2, fS3, fS4]:
        if p:
            print(f"  {os.path.basename(p)}")


if __name__ == "__main__":
    main()
