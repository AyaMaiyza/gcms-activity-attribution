"""Extract Activity Attribution — Streamlit app.

Run locally:   streamlit run app.py
"""

import io

import pandas as pd
import streamlit as st

from attribution import (Database, Model, Similarity, attribute, load_name_cache,
                         parse_peak_table)

# The class-support panel is an addition, not a dependency. A deployment that
# has picked up this file but not yet the matching attribution.py would
# otherwise fail to start on the import alone, taking the whole tool down for
# the sake of one panel. If the names are not there, the panel is skipped and
# everything else works.
try:
    from attribution import chemical_class, load_class_support
    CLASS_PANEL = True
except ImportError:
    CLASS_PANEL = False

    def chemical_class(_smiles):
        return None

    def load_class_support(*_a, **_k):
        return {}

st.set_page_config(page_title="Extract Activity Attribution",
                   page_icon="🧪", layout="wide")


@st.cache_resource(show_spinner="Loading the MIC reference database…")
def load(organism: str | None):
    db = Database(organism=organism)
    return db, Similarity(db), Model(), load_name_cache()


@st.cache_resource
def organisms():
    return Database().organisms


ORGS = organisms()

# Named, because an example has to select one of them by value.
REL_BOUND = "≤  lowest active concentration tested"
REL_EXACT = "=  titrated MIC"

# Worked examples. Each one carries its endpoint and organism, because the
# verdict depends on them as much as on the composition: the same extract is
# explained or unexplained according to the concentration it was active at.
# Only the first is a measured extract; the rest are constructed from compounds
# whose MIC this database holds, one per path the tool can take, so that each
# verdict can be seen at least once. "expect" says what to look for, not a
# number: the reported totals move with the similarity setting.
EXAMPLES = {
    "Sargassum aquifolium, methanol — real GC-MS run": dict(
        file="example_sargassum_methanol.csv", endpoint=25.0, unit="mg/mL",
        bound=True, organism="Staphylococcus aureus",
        about="30 peaks, 99.98% of chromatogram area, active at ≤ 25 mg/mL "
              "against *S. aureus* ATCC 25923. The one measured extract here.",
        expect="The identified fatty acids account for the endpoint many times "
               "over. The question a run like this raises is not what is "
               "missing but why the extract is so much weaker than its own "
               "composition predicts — peak area overstating mass, poor "
               "diffusion in agar, and binding in a crude matrix all push the "
               "same way."),
    "Fatty-acid profile, strongly active (≤ 25 µg/mL)": dict(
        file="example_fatty_acid_profile.csv", endpoint=25.0, unit="µg/mL",
        bound=True, organism="Staphylococcus aureus",
        about="Constructed: the chemistry a brown-alga extract usually shows — "
              "saturated fatty acids, a methyl ester, a fatty alcohol, phytol, "
              "squalene, an aldehyde, and two unidentified peaks.",
        expect="Nothing in it can account for activity at 25 µg/mL: palmitic "
               "acid is the best of them and is present at a fraction of its "
               "own MIC. Phytol, squalene, the alcohol and the aldehyde are "
               "refused outright — no training records for those head groups."),
    "The same profile, weakly active (≤ 1000 µg/mL)": dict(
        file="example_fatty_acid_profile.csv", endpoint=1000.0, unit="µg/mL",
        bound=True, organism="Staphylococcus aureus",
        about="The same composition as above, nothing changed but the endpoint.",
        expect="Now the fatty acids do account for it. The pair is worth running "
               "back to back: the arithmetic is driven by the endpoint, so an "
               "extract's composition explains its activity or fails to only "
               "relative to the concentration it was active at."),
    "A potent constituent present (≤ 100 µg/mL)": dict(
        file="example_potent_constituent.csv", endpoint=100.0, unit="µg/mL",
        bound=True, organism="Staphylococcus aureus",
        about="Constructed: α-linolenic and oleic acid at fractions high enough "
              "to matter. Both have measured MICs against this organism.",
        expect="α-linolenic acid very nearly accounts for the endpoint on its "
               "own, with the publication it was measured in cited. This is what "
               "an answer looks like when the tool has something to say."),
    "Unidentified peaks only (≤ 25 µg/mL)": dict(
        file="example_unidentified_only.csv", endpoint=25.0, unit="µg/mL",
        bound=True, organism="Staphylococcus aureus",
        about="Constructed: eight peaks with no structure — a chromatogram whose "
              "library match failed.",
        expect="Nothing attributed, nothing guessed, 100% of the area "
               "unaccounted for. Worth seeing: the tool says it cannot answer "
               "rather than ranking the peaks by size."),
    "A structure never measured (≤ 100 µg/mL)": dict(
        file="example_novel_structure.csv", endpoint=100.0, unit="µg/mL",
        bound=True, organism="Staphylococcus aureus",
        about="Constructed: arachidonic acid, which this database has no record "
              "of, plus two compounds the classifier is confident about.",
        expect="Arachidonic acid is where the settings show: with "
               "nearest-analogue estimates on it is read across from its "
               "closest measured relative and flagged as an estimate; with them "
               "off the classifier is asked, lands at p = 0.64 — inside the "
               "±0.15 band — and abstains instead of guessing."),
}

# A widget's key can only be written before that widget is created, so an
# example is loaded at the top of the run, from a flag its button sets. This has
# to happen above the sidebar, because an example sets the endpoint too.
_pending = st.session_state.pop("_load_example", None)
if _pending in EXAMPLES:
    ex = EXAMPLES[_pending]
    raw = open(f"data/{ex['file']}").read().split("\n", 1)[1]
    st.session_state["pasted"] = raw
    st.session_state["submitted"] = raw
    st.session_state["endpoint_value"] = ex["endpoint"]
    st.session_state["endpoint_unit"] = ex["unit"]
    st.session_state["relation"] = REL_BOUND if ex["bound"] else REL_EXACT
    if ex["organism"] in ORGS:
        st.session_state["organism"] = ex["organism"]
    st.session_state["loaded_example"] = _pending

# A banner that states the question the tool answers: a chromatogram, the
# concentration a compound needs to inhibit on its own, and the one peak that
# clears it. The wave ribbons are decoration; they are kept clear of the
# baseline so they never read as part of the trace.
_W, _H = 2160, 620
_BASE, _MIC_Y = 430, 300
_X1, _X2 = 760, 1460


def _peak(cx: float, w: float, h: float, base: float = _BASE) -> str:
    """One chromatographic peak as a smooth closed path."""
    return (f"M{cx - w},{base} "
            f"C{cx - w * .45},{base} {cx - w * .38},{base - h} {cx},{base - h} "
            f"C{cx + w * .38},{base - h} {cx + w * .45},{base} {cx + w},{base} Z")


def _band(y0, c1, c2, y1, dy):
    """A ribbon between one cubic curve and the same curve shifted down."""
    return (f"M-20,{y0} C{_X1},{c1} {_X2},{c2} {_W + 20},{y1} "
            f"L{_W + 20},{y1 + dy} C{_X2},{c2 + dy} {_X1},{c1 + dy} -20,{y0 + dy} Z")


def _cap(y0, c1, c2, y1, edge):
    """The area between a cubic curve and the top or bottom edge."""
    return (f"M-20,{edge} L{_W + 20},{edge} L{_W + 20},{y1} "
            f"C{_X2},{c2} {_X1},{c1} -20,{y0} Z")


_QUIET = [(195, 47, 58), (345, 38, 36), (530, 52, 90), (705, 42, 48),
          (1140, 45, 68), (1295, 34, 30), (1480, 52, 96), (1655, 38, 42),
          (1830, 48, 76), (1985, 34, 32)]
_FOCAL = (925, 58, 165)

HEADER_SVG = f"""
<svg viewBox="0 0 {_W} {_H}" role="img" xmlns="http://www.w3.org/2000/svg"
     aria-label="A chromatogram in which one peak rises above the concentration
                 a compound needs to inhibit on its own."
     style="display:block;width:100%;height:auto;border-radius:14px;margin:0 0 .4rem">
  <defs>
    <linearGradient id="bgw" x1="0" y1="0" x2="0" y2="1">
      <stop offset="0" stop-color="#ffffff"/><stop offset=".5" stop-color="#fbfdff"/>
      <stop offset="1" stop-color="#f3f9fd"/>
    </linearGradient>
    <linearGradient id="deepw" x1="0" y1="0" x2="1" y2="0">
      <stop offset="0" stop-color="#9cc6e8"/><stop offset=".55" stop-color="#cfe4f5"/>
      <stop offset="1" stop-color="#8fbfe4"/>
    </linearGradient>
    <linearGradient id="palew" x1="0" y1="0" x2="1" y2="0">
      <stop offset="0" stop-color="#d8e9f7"/><stop offset=".5" stop-color="#eef6fc"/>
      <stop offset="1" stop-color="#cfe2f3"/>
    </linearGradient>
  </defs>
  <rect width="{_W}" height="{_H}" rx="14" fill="url(#bgw)"/>
  <path d="{_cap(60, 280, -40, 128, 0)}" fill="url(#palew)" opacity=".9"/>
  <path d="{_band(34, 250, -70, 84, 34)}" fill="url(#deepw)" opacity=".8"/>
  <path d="{_band(110, 300, 0, 160, 20)}" fill="#8fbfe4" opacity=".30"/>
  <path d="M{_W + 20},-20 C{_W - 260},50 {_W - 150},140 {_W + 20},250 Z"
        fill="url(#deepw)" opacity=".28"/>
  <path d="{_cap(566, 474, 648, 524, _H)}" fill="url(#palew)" opacity=".9"/>
  <path d="{_band(560, 470, 646, 512, 30)}" fill="url(#deepw)" opacity=".8"/>
  <path d="{_band(516, 452, 608, 482, 16)}" fill="#8fbfe4" opacity=".30"/>
  <path d="M{_W + 20},{_H + 20} C{_W - 260},{_H - 50} {_W - 150},{_H - 140} {_W + 20},{_H - 250} Z"
        fill="url(#deepw)" opacity=".28"/>
  <g fill="#c3d6e4" fill-opacity=".55" stroke="#a9c2d6" stroke-opacity=".9"
     stroke-width="2.4">
    {''.join(f'<path d="{_peak(*p)}"/>' for p in _QUIET)}
  </g>
  <path d="{_peak(*_FOCAL)}" fill="#7cbbe8" fill-opacity=".62"
        stroke="#1f8ad0" stroke-width="4.5" stroke-linejoin="round"/>
  <circle cx="{_FOCAL[0]}" cy="{_BASE - _FOCAL[2] - 8}" r="15" fill="#1f8ad0"/>
  <line x1="70" y1="{_MIC_Y}" x2="1960" y2="{_MIC_Y}" stroke="#d9641e"
        stroke-width="5" stroke-dasharray="26 20" stroke-linecap="round"/>
  <text x="1995" y="{_MIC_Y + 15}" font-size="46" font-weight="600"
        fill="#d9641e" font-family="system-ui,-apple-system,sans-serif">MIC</text>
  <line x1="70" y1="{_BASE}" x2="2090" y2="{_BASE}" stroke="#9fb4c4"
        stroke-opacity=".8" stroke-width="2.6"/>
</svg>
"""

st.markdown(HEADER_SVG, unsafe_allow_html=True)
st.title("Extract Activity Attribution")
st.caption("Which compound in an extract can account for its antibacterial "
           "activity — and which should you isolate first?")

# ---------------------------------------------------------------- sidebar ---
with st.sidebar:
    st.header("Organism")
    org = st.selectbox("Reference MIC data", sorted(ORGS), key="organism",
                       format_func=lambda o: f"{o}  ({ORGS[o]:,} records)")
    db, sim, model, name_cache = load(org)
    st.caption(f"{len(db):,} structures · {db.n_records:,} records · "
               f"{db.n_documents:,} source publications")
    if len(ORGS) == 1:
        st.caption("Add another organism with `python build_database.py`; "
                   "see the README.")

    st.header("Extract endpoint")
    rel = st.radio("Relation", [REL_BOUND, REL_EXACT], key="relation",
                   help="Choose ≤ if the assay only showed the extract was active at "
                        "the lowest concentration tested. Every result is then an "
                        "upper bound: the true endpoint is lower, which makes the "
                        "shortfall larger, not smaller.")
    is_bound = rel.startswith("≤")
    c1, c2 = st.columns([2, 1])
    value = c1.number_input("Value", min_value=0.0, value=25.0, step=1.0,
                            key="endpoint_value")
    unit = c2.selectbox("Unit", ["µg/mL", "mg/mL"], key="endpoint_unit")
    endpoint = value * (1000.0 if unit == "mg/mL" else 1.0)

    st.header("Composition")
    basis = st.radio("The second column is", ["GC-MS peak area %",
                                              "calibrated mass %"],
                     help="Peak area is a relative detector response, not a mass "
                          "fraction. If you have calibrated against standards, say "
                          "so — the assumption is then no longer needed.")
    input_is_mass = basis.startswith("calibrated")

    st.header("Matching")
    use_sim = st.toggle("Use nearest-measured-analogue estimates", value=True,
                        disabled=not sim.available,
                        help="When a compound is not in the database, estimate from "
                             "its closest measured analogue. Flagged as an estimate.")
    thr = st.slider("Minimum similarity to accept", 0.30, 0.95, 0.65, 0.05,
                    disabled=not (use_sim and sim.available))
    st.caption(
        "Measured on this database, atom-pair Tanimoto: unrelated compounds sit at "
        "0.12 (median) and 0.28 (95th percentile), so a threshold below about 0.3 "
        "accepts noise. The 0.4 commonly used for read-across comes from ECFP "
        "studies; ECFP4 0.40 falls at the same percentile as atom-pair **0.43**, so "
        "0.4–0.45 here is the equivalent of that convention. Note that MIC is a "
        "noisier endpoint than IC50 — repeated measurements of one compound in this "
        "database differ by about 2× at the median — so a looser threshold buys less "
        "than it would for IC50.")
    if not sim.available:
        st.caption("RDKit is not installed, so similarity search is off. "
                   "`pip install rdkit` to enable it.")
    st.header("Model confidence")
    band = st.slider("Abstain when |p − 0.5| is within", 0.0, 0.30, 0.15, 0.05,
                     help="The classifier gives no verdict inside this band.")
    st.caption(
        "Abstention helps, and by a smaller margin than this caption first "
        "claimed. Re-measured on 12,742 structures with leave-publication-out "
        "folds: answering every compound gives balanced accuracy 0.62, "
        "abstaining inside ±0.15 keeps 83% and gives 0.64, and ±0.25 keeps 71% "
        "and gives **0.65**. An earlier run of a different pipeline reported "
        "0.79 at 43% coverage; that figure did not reproduce and has been "
        "withdrawn. Coverage is traded for reliability, and an abstention is "
        "reported as such rather than guessed.")

    use_net = st.toggle("Look names up on PubChem", value=True,
                        help="Names not in the shipped cache are resolved online. "
                             "Turn off to work entirely offline.")

# ------------------------------------------------------------------ input ---
st.subheader("Composition")
st.caption("One compound per line: **name, fraction, SMILES** — tabs or commas. "
           "Give a name, a SMILES, or both; a name alone is resolved to a structure.")

# A widget's key can only be written BEFORE the widget is created, so the
# example is loaded at the top of the run, from a flag the button sets. Writing
# st.session_state["pasted"] after the text area exists raises.
if st.session_state.pop("_load_example", False):
    st.session_state["pasted"] = open(
        "data/example_sargassum_methanol.csv").read().split("\n", 1)[1]
    st.session_state["submitted"] = st.session_state["pasted"]

# Everything that defines the extract sits in one form, so nothing is analysed
# until Run is pressed: a long composition is edited line by line, and a rerun
# on every keystroke's blur makes that unusable. The sidebar stays outside the
# form, so changing organism or endpoint re-analyses what was last submitted.
with st.form("composition", border=False):
    tab_paste, tab_upload, tab_example = st.tabs(
        ["Paste", "Upload CSV", "Worked example"])
    with tab_paste:
        st.text_area("Composition", height=230, key="pasted",
                     label_visibility="collapsed",
                     placeholder="palmitic acid, 11.16\n"
                                 "phytol, 15.64\n"
                                 "methyl palmitate, 8.34, COC(=O)CCCCCCCCCCCCCCC\n"
                                 "unidentified peak, 4.05")
    with tab_upload:
        up = st.file_uploader("CSV with a compound column, a fraction column, "
                              "and optionally smiles", type="csv")
    with tab_example:
        chosen = st.selectbox("Example", list(EXAMPLES), key="example_choice",
                              label_visibility="collapsed")
        st.write(EXAMPLES[chosen]["about"])
        st.caption(f"**What to look for.** {EXAMPLES[chosen]['expect']}")
        st.caption("Loading an example sets the organism, the endpoint and the "
                   "relation with it, and runs straight away.")
        load_example = st.form_submit_button("Load and run this example")
    run = st.form_submit_button("Run", type="primary", use_container_width=True)

if load_example:
    st.session_state["_load_example"] = st.session_state["example_choice"]
    st.rerun()

if st.session_state.get("loaded_example"):
    st.caption(f"Showing the worked example **{st.session_state['loaded_example']}**. "
               "Edit the composition, or change anything in the sidebar, to take "
               "it over as your own starting point.")

if run:
    # Pressing Run means this is the user's own input now, whatever it started as.
    st.session_state["loaded_example"] = None
    submitted = st.session_state.get("pasted", "")
    if up is not None:
        df_in = pd.read_csv(up)
        cols = {c.lower().strip(): c for c in df_in.columns}
        name_c = next((cols[c] for c in ("compound", "name") if c in cols), None)
        frac_c = next((cols[c] for c in ("area_percent", "area", "mass_percent",
                                         "fraction", "percent") if c in cols), None)
        smi_c = next((cols[c] for c in ("smiles", "structure") if c in cols), None)
        if frac_c is None or (name_c is None and smi_c is None):
            st.error("Need a fraction column, and a compound/name or smiles column. "
                     f"Found: {list(df_in.columns)}")
            submitted = ""
        else:
            df_in = df_in.fillna("")
            submitted = "\n".join(
                f"{r[name_c] if name_c else ''}\t{r[frac_c]}\t"
                f"{r[smi_c] if smi_c else ''}" for _, r in df_in.iterrows())
            st.success(f"Read {len(df_in)} rows.")
    st.session_state["submitted"] = submitted

# The last submission is kept, so adjusting the organism, the endpoint or a
# threshold re-analyses it without retyping anything.
text = st.session_state.get("submitted", "")
if not text.strip():
    st.info("Paste a composition, upload a CSV, or load the worked example — "
            "then press **Run**.")
    st.stop()

# Edited text that has not been run would otherwise sit above results computed
# from the previous version, with nothing to say so.
pasted_now = st.session_state.get("pasted", "")
if pasted_now.strip() and pasted_now.strip() != text.strip():
    st.warning("The composition above has been edited since the last run. "
               "Everything below still describes the previous one — press "
               "**Run** to analyse the new text.")

peaks, skipped = parse_peak_table(text)

# Every concentration is endpoint x fraction/100, so a composition that does not
# cover the chromatogram silently produces a confident-looking answer about a
# part of it. A GC-MS run normally totals 97-100%; a partial table totals far
# less, and nothing downstream says so.
_area = sum(float(f) for _, f, _ in peaks)
if peaks and _area < 95.0:
    st.warning(
        f"The composition adds up to **{_area:.1f}%** of the chromatogram, not "
        f"~100%. Everything below is computed from these peaks alone — the "
        f"missing {100 - _area:.1f}% is absent, not counted as unattributable. "
        f"Entering the rest can only raise the explained percentage, so treat "
        f"the shortfall here as the largest it could be, not the real one.",
        icon="📄")
elif peaks and _area > 105.0:
    st.warning(
        f"The fractions add up to **{_area:.1f}%**, above 100%. Each compound's "
        f"concentration at the endpoint is scaled by its fraction, so every "
        f"value below is inflated by about {_area / 100:.2f}×. Check for a "
        f"duplicated peak or a column that is not a percentage.",
        icon="📄")
if skipped:
    st.warning(f"Skipped line(s) {skipped} — no numeric fraction found.")
if not peaks:
    st.error("Nothing read. Each line needs a number for the fraction.")
    st.stop()

with st.spinner("Matching compounds…"):
    a = attribute(peaks, endpoint, model, db,
                  sim=sim if (use_sim and sim.available) else None,
                  name_cache=name_cache, allow_network=use_net,
                  endpoint_is_bound=is_bound, input_is_mass=input_is_mass,
                  sim_threshold=thr, abstain_band=band)

unresolved = [p.name for p in a.peaks if p.resolved_by == "unresolved" and p.name]
if unresolved:
    st.warning("No structure found for: **" + ", ".join(unresolved) + "** — "
               "add a SMILES for these, or their area stays unattributable.", icon="🔍")

# --------------------------------------------------------------- priority ---
st.subheader("Isolation priority")
st.caption("Ranked by how close each compound comes to accounting for the activity "
           "on its own. A compound short of the endpoint is listed with the factor "
           "by which its potency would have to exceed every reported value for it "
           "to be the active principle; one already present above its own MIC is "
           "listed with the factor by which it exceeds it.")

combine = st.toggle("Combine peaks of the same structure", value=True,
                    help="A chromatogram often splits one compound across several "
                         "peaks. For deciding what to isolate, the fractions add.")
ranking = a.priority_by_compound if combine else a.priority
pri = [p for p in ranking if p.shortfall is not None][:12]
if pri:
    st.dataframe(pd.DataFrame([{
        "rank": i + 1, "compound": p.name, "fraction %": p.fraction_percent,
        "present at endpoint (µg/mL)": round(p.conc_at_endpoint, 3),
        "its own MIC (µg/mL)": p.own_mic_text,
        "vs its own MIC": (f"{p.fic:,.1f}× over" if p.fic and p.fic >= 1
                           else f"{p.shortfall:,.1f}× short"),
        "basis": p.basis.replace("_", " "),
    } for i, p in enumerate(pri)]), hide_index=True, use_container_width=True)
    best = pri[0]
    if best.fic and best.fic >= 1:
        st.info(f"**{best.name} already exceeds its own inhibitory concentration** "
                f"— present at {best.conc_at_endpoint:,.1f} µg/mL against "
                f"{best.own_mic_text} µg/mL, a factor of **{best.fic:,.1f}×**. "
                "It accounts for the activity on its own, so there is no "
                "unidentified principle to isolate. What such a result raises "
                "instead is why the extract is not more active than it is: peak "
                "area overstating mass, poor diffusion of the compound in agar, "
                "and binding in a crude matrix all push that way.", icon="🎯")
    else:
        st.info(f"**Closest candidate: {best.name}** — present at "
                f"{best.conc_at_endpoint:.2f} µg/mL where it needs "
                f"{best.own_mic_text} µg/mL, so it falls short by "
                f"**{best.shortfall:,.1f}×**. "
                + ("Nothing in this list is within 2× of accounting for the activity."
                   if best.shortfall > 2 else
                   "This is close enough to be worth isolating and testing directly."),
                icon="🎯")
else:
    st.error("No compound could be given an inhibitory concentration, so nothing can "
             "be ranked. See the reasons in the table below.", icon="⛔")

no_value = [p for p in ranking if p.shortfall is None]
if no_value:
    with st.expander(f"{len(no_value)} compound(s) could not be given a value "
                     f"({a.area_unattributable:.1f}% of the total) — and why"):
        st.dataframe(pd.DataFrame([{
            "compound": p.name, "fraction %": p.fraction_percent,
            "class": p.head_group, "reason": p.note,
        } for p in no_value]), hide_index=True, use_container_width=True)

# ------------------------------------------------------------- additivity ---
st.subheader("Can the identified compounds account for the activity?")
_contrib = [p for p in ranking if p.fic]
_bounded = [p for p in _contrib if p.own_mic_text.strip()[:1] in (">", "≥")]
_defined = not _bounded
if a.sum_fic <= 0:
    st.error(f"**Nothing could be attributed.** No compound has a measured value and "
             f"the model refused every one. The whole {a.area_unattributable:.1f}% is "
             f"unattributable, so the activity cannot be assigned to the identified "
             f"constituents on the evidence available.", icon="⛔")
elif a.sum_fic < 1:
    msg = (f"**Shortfall.** Together they account for **{a.percent_explained:.1f}%** "
           f"of the inhibition required at {'≤ ' if is_bound else ''}"
           f"{endpoint:,.0f} µg/mL. Closing the gap needs "
           f"**{a.synergy_needed:.1f}×** synergy, or an active principle among the "
           f"{a.area_unattributable:.1f}% with no value.")
    if is_bound:
        msg += " The endpoint is an upper bound, so this percentage is one too."
    st.error(msg, icon="⚠️")
else:
    if _defined:
        st.success(f"**Additivity reached** at {a.percent_explained:.1f}%. This does not "
                   f"establish that they *are* responsible: every assumption favours them. "
                   f"It can also mean the endpoint was measured too high.", icon="✅")
    else:
        st.warning(
            f"**They reach the concentrations, but the total is not a number.** "
            f"{len(_bounded)} of the {len(_contrib)} contributing values are not "
            f"inhibitory concentrations: each is the highest concentration at which that "
            f"compound was tested *without* inhibition, so its real value lies above the "
            f"figure shown and the ratio formed against it is a ceiling, not a measurement. "
            f"What the evidence supports is that these constituents reach concentrations at "
            f"or above the highest ever tested against this organism — not by how much they "
            f"exceed their inhibitory concentrations, which is unknown.", icon="⚠️")

# A ">" or "≥" value is not an inhibitory concentration: it is the highest
# concentration tested without inhibition. The true value lies above it, so the
# ratio formed against it is an upper bound and a sum over such ratios has a
# ceiling but no value. Showing one number would state more than is known.
m1, m2, m3, m4 = st.columns(4)
m1.metric("ΣFIC" if _defined else "ΣFIC ceiling",
          f"{a.sum_fic:.3f}" if _defined else f"≤ {a.sum_fic:.3f}")
m2.metric("Explained", f"{a.percent_explained:.1f}%")
m3.metric("Synergy needed", f"{a.synergy_needed:.1f}×" if a.synergy_needed else "—")
m4.metric("Unattributable", f"{a.area_unattributable:.1f}%",
          help=f"of {a.area_total:.1f}% of the chromatogram entered. Peaks you "
               f"did not enter at all are not in this figure.")

if _defined:
    st.caption("⚠️ ΣFIC is a sum, so one disputed MIC can dominate it. The per-compound "
               "figures above are the robust reading: each survives a large error in "
               "its own inputs.")
else:
    st.caption(f"⚠️ {len(_bounded)} of the {len(_contrib)} values behind this sum carry "
               "**>** or **≥**, meaning the compound was not inhibited up to that "
               "concentration. Its inhibitory concentration is somewhere above the figure "
               "shown, so every ratio built on it is a ceiling and the sum has no defined "
               "value. Read the per-compound column, not the total.")
st.caption("Where each inhibitory concentration came from, as % of the "
           f"{a.area_total:.1f}% entered")
# Short labels: Streamlit truncates a long category name on the y-axis, and a
# label cut to "class verdict from…" tells the reader nothing.
st.bar_chart(pd.DataFrame({"fraction %": [
    a.area_literature, a.area_similar, a.area_model, a.area_unattributable]},
    index=["measured", "analogue", "model", "no value"]), horizontal=True)
st.caption("**measured** — a MIC for that exact structure in the reference "
           "database · **analogue** — read across from its nearest measured "
           "relative · **model** — the classifier's verdict · **no value** — "
           "no structure, outside the model's domain, or too close to call.")

# ------------------------------------------------------------------ table ---
BASIS = {"literature": "📗 measured", "similar": "📙 analogue estimate",
         "model": "📘 model", "model_active": "🔎 model: active",
         "model_unsure": "🤷 model: too close to call", "none": "❌ no value"}
df = pd.DataFrame([{
    "compound": p.name, "resolved by": p.resolved_by, "class": p.head_group,
    "fraction %": p.fraction_percent,
    "present at endpoint (µg/mL)": round(p.conc_at_endpoint, 3),
    "its own MIC (µg/mL)": p.own_mic_text, "basis": BASIS[p.basis],
    "shortfall ×": round(p.shortfall, 3) if p.shortfall is not None else None,
    "FIC": round(p.fic, 5) if p.fic is not None else None,
    "note": p.note, "SMILES": p.smiles,
} for p in ranking])

st.subheader("Every compound")
st.dataframe(df, hide_index=True, use_container_width=True)

# ------------------------------------------------- what the data supports ---
# A declared limit, not a hidden one. These figures describe the reference
# DATABASE, measured with a standard model (ECFP4 count into logistic
# regression, leave-publication-out) by class_support.py. They are not the
# confidence of this app's lipid classifier, which has its own validation; they
# answer whether the published record can support read-across in a given
# chemistry at all. Where it cannot, the user should see that before trusting
# an estimate rather than after.
support = load_class_support(org)
if support:
    classes = support.get("classes", {})
    seen = {}
    for p in a.peaks:
        k = chemical_class(p.smiles) if p.smiles else None
        if k:
            seen.setdefault(k, []).append(p.name or p.smiles)
    if seen:
        with st.expander("What the reference data supports for these compounds",
                         expanded=any(
                             (classes.get(k, {}).get("auroc") or 0) < 0.6
                             or classes.get(k, {}).get("n", 0) < 150
                             for k in seen)):
            rows = []
            for k, names in sorted(seen.items(),
                                   key=lambda kv: -len(kv[1])):
                c = classes.get(k, {})
                au, n = c.get("auroc"), c.get("n", 0)
                # Below ~150 structures the class AUROC is itself too noisy to
                # quote: showing a number and calling it unjudgeable in the
                # same row asks the reader to hold two contradictory things.
                # So the number is withheld exactly when it cannot be trusted.
                if n < 150 or au is None:
                    shown, verdict = "—", f"only {n} structures — too few to judge"
                elif au < 0.55:
                    shown, verdict = au, "at or near chance — do not rely on an estimate"
                elif au < 0.65:
                    shown, verdict = au, "weak"
                elif au < 0.70:
                    shown, verdict = au, "moderate"
                else:
                    shown, verdict = au, "the best this database does"
                rows.append({
                    "chemical class": k,
                    "your compounds": len(names),
                    "structures in the reference set": n,
                    "% of the database": (f"{100 * c.get('fraction_of_database', 0):.2f}%"
                                          if n else "—"),
                    "AUROC there": shown,
                    "what that means": verdict,
                })
            st.dataframe(pd.DataFrame(rows), hide_index=True,
                         use_container_width=True)
            st.caption(
                f"Measured on the shipped database for "
                f"{support.get('organism', org)} at "
                f"{support.get('cutoff_ug_ml', 32):g} µg/mL with "
                f"{support.get('protocol', 'a standard model')}; overall AUROC "
                f"{support['overall']['auroc']:.3f} across all "
                f"{support['overall']['n']:,} structures. A class where a "
                f"standard model sits at chance is a class the published record "
                f"does not support, whatever model is used. Regenerate with "
                f"`python class_support.py`.")
            worst = min(seen, key=lambda k: classes.get(k, {}).get("auroc") or 0)
            wc = classes.get(worst, {})
            if (wc.get("auroc") or 0) < 0.60 or wc.get("n", 0) < 150:
                st.warning(
                    f"Most of what you entered falls in **{worst}** — "
                    f"{wc.get('n', 0)} structures, "
                    f"{100 * wc.get('fraction_of_database', 0):.2f}% of the "
                    f"reference set"
                    + (f", AUROC {wc['auroc']} there" if wc.get("auroc")
                       and wc.get("n", 0) >= 150 else "")
                    + ". Literature values measured for the exact compound are "
                    "still sound; analogue estimates and model verdicts in this "
                    "chemistry are not, and should be treated as untested.")

cA, cB = st.columns(2)
buf = io.StringIO()
df.to_csv(buf, index=False)
cA.download_button("Download the table (CSV)", buf.getvalue(),
                   file_name="attribution.csv", mime="text/csv",
                   use_container_width=True)

refs = sorted({c for p in a.peaks for c in p.citations})
if refs:
    lines = [f"Reference MIC values were taken from ChEMBL for "
             f"{org} ({len(db):,} structures from {db.n_documents:,} publications). "
             f"Values used in this analysis derive from:", ""]
    lines += [f"  {i + 1}. {r}" for i, r in enumerate(refs)]
    cB.download_button(f"Download the {len(refs)} source references (TXT)",
                       "\n".join(lines), file_name="references.txt",
                       mime="text/plain", use_container_width=True)

# ----------------------------------------------------------------- method ---
with st.expander("How the numbers are computed"):
    st.markdown(r"""
Each compound is assumed present at its stated fraction. At the extract's endpoint
$C_\text{ext}$, compound $i$ is present at $C_i = C_\text{ext}\,\text{frac}_i/100$,
and its fractional inhibitory concentration is $\mathrm{FIC}_i = C_i/\mathrm{MIC}_i$.
Under Loewe additivity a mixture that just inhibits growth satisfies
$\sum\mathrm{FIC}=1$.

The **shortfall** is $1/\mathrm{FIC}_i = \mathrm{MIC}_i/C_i$: the factor by which that
compound would have to be more potent than any reported value for it to be the active
principle on its own. It is the robust reading, because it survives a large error in
the fraction or in the reference MIC. $\sum\mathrm{FIC}$ is a sum, so a single
disputed value can dominate it — read it as a bound, not an estimate.

Everything is one-sided in favour of the identified compounds: the **lowest** reported
MIC is used, peak area is treated as mass unless you say it is calibrated, and
compounds with no value contribute nothing. So a large shortfall is a sound exclusion;
a small one is a lead, not a conclusion.
""")

with st.expander("The model, and when it refuses"):
    v = model.validation
    st.dataframe(pd.DataFrame([
        {"validation": "chemical class represented in training",
         "AUROC": v["in_domain"]["auroc"], "accuracy": v["in_domain"]["accuracy"],
         "sensitivity": v["in_domain"]["sensitivity"],
         "specificity": v["in_domain"]["specificity"]},
        {"validation": "chemical class held out of training",
         "AUROC": v["head_group_held_out"]["auroc"],
         "accuracy": v["head_group_held_out"]["accuracy"],
         "sensitivity": v["head_group_held_out"]["sensitivity"],
         "specificity": v["head_group_held_out"]["specificity"]},
    ]), hide_index=True, use_container_width=True)
    st.markdown(f"""
The second row is why the app refuses rather than guesses: held out of its chemical
class, the classifier is close to chance. It answers only for classes with enough
training support — {', '.join(f"**{g}** ({model.m['group_support'][g]} records)"
                              for g in model.m['group_support'])} — and reports the
reason for every refusal. A compound it calls *active* is flagged but adds no FIC,
because a class is not a concentration.

**No MIC is predicted for a new structure.** Tested across six laboratories that
failed badly — the same compound is reported up to 15× apart between them — so it is
not offered. Where a compound is absent from the database, the app offers its nearest
measured analogue and labels it an estimate.
""")

with st.expander("Why atom-pair fingerprints, not ECFP"):
    st.markdown("""
Similarity search uses atom-pair fingerprints, which encode topological distances.
A binary circular fingerprint cannot be used for this chemistry: **ECFP4 assigns
Tanimoto 1.000 to every saturated fatty acid from C7 to C20, and to every
1-alkanol from C6 to C20** — one point in its feature space. Yet 1-tridecanol
inhibits at 4 µg/mL and 1-octadecanol not at all above 512, measured in one
laboratory on one strain. MACCS keys and the RDKit path fingerprint collapse the
same series. Reproduce it with `python descriptor_failure.py`.

Atom-pair is **not** the best descriptor by aggregate performance. Benchmarked
over eight organisms, nine descriptors and five models with
leave-publication-out cross-validation, it ranks fourth of nine — mean AUROC
0.734 against 0.741 for ECFP4 count. It is used here because it separates every
reference homologous series and is the only descriptor that ranks them in the
right direction, which is what read-across among lipids needs.

That benchmark also refuted the idea that an aggregate metric would *prefer* a
degenerate descriptor: it selected ECFP4 count, which collapses nothing. The
honest finding is that the metric is **blind** to the degeneracy rather than
biased toward it — all nine descriptors sit within 0.046 AUROC, the
per-organism winner is unstable, and in three of the eight organisms the best
descriptor by the standard metric collapses series entirely. Full result in
BENCHMARK_RESULTS.md in the repository.
""")

with st.expander("Limits to report alongside any result"):
    st.markdown("""
- **Peak area is not mass** without per-compound response calibration. Switch the
  sidebar to *calibrated mass %* only if you really have calibrated.
- **A spectral-library match is not an identification.** Confirm with authentic
  standards or retention indices before naming a compound in print.
- **Additivity may not hold.** Membrane-active lipids can act together; the synergy
  factor is the amount by which additivity would have to be wrong.
- **Reference MICs come from many laboratories.** The same compound can differ by
  orders of magnitude; where several records exist, the spread is shown in the note.
  The lowest is used.
- **An analogue estimate is not a measurement** of the compound you entered.
- **An agar-diffusion endpoint is not a broth MIC** — treat it as a bound.
""")

st.caption(f"Reference data: ChEMBL, {org} — {len(db):,} structures, "
           f"{db.n_records:,} records, {db.n_documents:,} publications. "
           f"Names resolved against a {len(name_cache)}-compound cache"
           + (" and PubChem." if use_net else " (PubChem lookup off)."))
