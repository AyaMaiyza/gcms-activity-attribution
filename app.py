"""Extract Activity Attribution — Streamlit app.

Run locally:   streamlit run app.py
"""

import io

import pandas as pd
import streamlit as st

from attribution import Model, attribute, load_literature, parse_peak_table

st.set_page_config(page_title="Extract Activity Attribution",
                   page_icon="🧪", layout="wide")


@st.cache_resource
def load():
    return Model(), load_literature()


model, literature = load()

st.title("Extract Activity Attribution")
st.caption("How much of a crude extract's antibacterial activity can its "
           "GC-MS-identified compounds actually account for?")

st.info(
    "**The question.** At the concentration where the extract inhibits growth, "
    "is any identified compound present at or above its own inhibitory "
    "concentration? If the sum falls short, the active principle is not among "
    "the compounds you identified — or the components are acting together.",
    icon="❓")

# ---------------------------------------------------------------- sidebar ---
with st.sidebar:
    st.header("Extract endpoint")
    rel = st.radio(
        "Relation", ["≤  lowest active concentration tested", "=  titrated MIC"],
        help="If the assay only showed the extract was active at the lowest "
             "concentration tested, choose ≤. Every result is then an upper "
             "bound: the true endpoint is lower, which makes the shortfall "
             "larger, not smaller.")
    is_bound = rel.startswith("≤")
    col_a, col_b = st.columns([2, 1])
    value = col_a.number_input("Value", min_value=0.0, value=25.0, step=1.0)
    unit = col_b.selectbox("Unit", ["µg/mL", "mg/mL"])
    endpoint = value * (1000.0 if unit == "mg/mL" else 1.0)
    st.metric("Endpoint used", f"{endpoint:,.0f} µg/mL")

    st.divider()
    st.header("The model")
    v = model.validation
    st.dataframe(pd.DataFrame([
        {"validation": "head group represented in training",
         "AUROC": v["in_domain"]["auroc"], "accuracy": v["in_domain"]["accuracy"],
         "sens.": v["in_domain"]["sensitivity"], "spec.": v["in_domain"]["specificity"]},
        {"validation": "head group held out of training",
         "AUROC": v["head_group_held_out"]["auroc"],
         "accuracy": v["head_group_held_out"]["accuracy"],
         "sens.": v["head_group_held_out"]["sensitivity"],
         "spec.": v["head_group_held_out"]["specificity"]},
    ]), hide_index=True, use_container_width=True)
    st.caption(
        "The second row is why the app refuses rather than guesses: outside the "
        "chemical classes it was trained on, the classifier is close to chance. "
        "It supplies a **class**, never an MIC in µg/mL — that was tested across "
        "laboratories and failed, so it is not offered.")

# ------------------------------------------------------------------ input ---
st.subheader("GC-MS peak list")

tab_paste, tab_upload, tab_example = st.tabs(["Paste", "Upload CSV", "Worked example"])
text = ""

with tab_paste:
    text = st.text_area(
        "One peak per line — compound name, peak area %, SMILES — tabs or commas",
        height=220, key="pasted",
        placeholder="palmitic acid, 11.16, CCCCCCCCCCCCCCCC(=O)O\n"
                    "phytol, 15.64, CC(C)CCCC(C)CCCC(C)CCCC(C)=CCO")

with tab_upload:
    up = st.file_uploader("CSV with columns: compound, area_percent, smiles", type="csv")
    if up is not None:
        df_in = pd.read_csv(up)
        need = {"compound", "area_percent", "smiles"}
        if not need.issubset(df_in.columns):
            st.error(f"CSV needs the columns {sorted(need)}; found {list(df_in.columns)}")
        else:
            df_in["smiles"] = df_in["smiles"].fillna("")
            text = "\n".join(
                f"{r.compound}\t{r.area_percent}\t{r.smiles}" for r in df_in.itertuples())
            st.success(f"Read {len(df_in)} peaks.")

with tab_example:
    st.write("Methanol extract of *Sargassum* sp., one GC-MS run, 30 peaks, "
             "99.98% of chromatogram area. Endpoint ≤ 25 µg/mL against "
             "*Staphylococcus aureus* ATCC 25923.")
    if st.button("Load this example"):
        st.session_state["pasted"] = open(
            "data/example_sargassum_methanol.csv").read().split("\n", 1)[1]
        st.rerun()

if not text:
    st.stop()

peaks, skipped = parse_peak_table(text)
if skipped:
    st.warning(f"Skipped line(s) {skipped} — could not read a numeric area.")
if not peaks:
    st.error("No peaks read. Check the format.")
    st.stop()

# ----------------------------------------------------------------- result ---
a = attribute(peaks, endpoint, model, literature, endpoint_is_bound=is_bound)

st.subheader("Result")
if a.sum_fic <= 0:
    st.error(
        f"**Nothing could be attributed.** None of the {len(a.peaks)} peaks has a "
        f"measured MIC in the built-in set, and the model refused every one of "
        f"them — see the reason against each compound below. The whole "
        f"{a.area_unattributable:.1f}% of chromatogram area is unattributable, so "
        f"this extract's activity cannot be assigned to its identified "
        f"constituents on the evidence available.", icon="⛔")
elif a.sum_fic < 1:
    msg = (f"**Shortfall.** The identified compounds account for "
           f"**{a.percent_explained:.1f}%** of the inhibition required at an "
           f"endpoint of {'≤ ' if is_bound else ''}{endpoint:,.0f} µg/mL. "
           f"Closing the gap would need **{a.synergy_needed:.1f}×** synergy, or "
           f"an active principle among the {a.area_unattributable:.1f}% of "
           f"chromatogram area with no value.")
    if is_bound:
        msg += (" Because the endpoint is an upper bound, this percentage is "
                "an upper bound too.")
    st.error(msg, icon="⚠️")
else:
    st.success(
        f"**Additivity reached.** The identified compounds account for "
        f"{a.percent_explained:.1f}% of the inhibition required. This does not "
        f"establish that they *are* responsible: every assumption in the "
        f"calculation favours them.", icon="✅")

if a.candidates:
    st.warning("Classified active by the model but not quantifiable, so they add "
               "no FIC: **" + ", ".join(a.candidates) + "**", icon="🔎")

m1, m2, m3, m4 = st.columns(4)
m1.metric("ΣFIC", f"{a.sum_fic:.3f}", help="1.0 means additivity alone explains the activity")
m2.metric("Inhibition explained", f"{a.percent_explained:.1f}%")
m3.metric("Synergy needed", f"{a.synergy_needed:.1f}×" if a.synergy_needed else "—")
m4.metric("Unattributable area", f"{a.area_unattributable:.1f}%",
          help=f"of {a.area_total:.1f}% total area read")

st.caption("Where each compound's inhibitory concentration came from")
st.bar_chart(pd.DataFrame({
    "chromatogram area %": [a.area_literature, a.area_model, a.area_unattributable]},
    index=["measured in the literature", "class verdict from the model",
           "no value — unattributable"]), horizontal=True)

BASIS = {"literature": "📗 literature", "model": "📘 model",
         "model_active": "🔎 model: active", "none": "❌ no value"}
df = pd.DataFrame([{
    "compound": p.name, "class": p.head_group, "area %": p.area_percent,
    "conc. at endpoint (µg/mL)": round(p.conc_at_endpoint, 3),
    "its own MIC (µg/mL)": p.own_mic_text,
    "basis": BASIS[p.basis], "note": p.note,
    "FIC": round(p.fic, 4) if p.fic is not None else None,
} for p in a.peaks]).sort_values(["FIC", "area %"], ascending=False, na_position="last")

st.subheader("Per-compound contribution")
st.dataframe(df, hide_index=True, use_container_width=True)

buf = io.StringIO()
df.to_csv(buf, index=False)
st.download_button("Download this table as CSV", buf.getvalue(),
                   file_name="attribution.csv", mime="text/csv")

# ------------------------------------------------------------------ method ---
with st.expander("How the number is computed"):
    st.markdown(r"""
Each compound is assumed present at its peak-area fraction. At the extract's
endpoint $C_\text{ext}$, compound $i$ is present at

$$C_i = C_\text{ext}\times \frac{\text{area}_i}{100}$$

and its fractional inhibitory concentration is $\mathrm{FIC}_i = C_i / \mathrm{MIC}_i$.
Under Loewe additivity a mixture that just inhibits growth satisfies
$\sum \mathrm{FIC} = 1$. So $\sum\mathrm{FIC}$ over the identified compounds is
the fraction of the required inhibition they can account for, and
$1/\sum\mathrm{FIC}$ is the synergy that would have to exist to close the gap.

The calculation is deliberately one-sided: peak area is treated as mass, the
**lowest** reported MIC is taken for every compound, and compounds with no value
contribute nothing. Each choice inflates $\sum\mathrm{FIC}$. A value well below 1
is therefore a robust exclusion; a value near or above 1 is **not** evidence that
the identified compounds are responsible.
""")

with st.expander("Limits to report alongside the result"):
    st.markdown("""
- **Peak area is not mass.** Without per-compound response calibration, area % is
  a relative detector response. Treating it as mass % is an assumption favourable
  to the identified compounds.
- **Library identification is tentative.** A spectral-library match is not an
  identification. Confirm with authentic standards or retention indices before
  naming a compound in print.
- **Additivity may not hold.** Membrane-active lipids can act together; the
  synergy factor is the amount by which additivity would have to be wrong.
- **Literature MICs come from different laboratories.** The same compound can
  differ by orders of magnitude between papers; where several records exist the
  spread is shown in the note column. The lowest is used.
- **An agar-diffusion endpoint is not a broth MIC.** If the extract value came
  from a zone-of-inhibition series, say so and treat it as a bound.
- **No MIC is predicted for a new structure.** That was tested across
  laboratories and failed, so the app does not offer it.
""")

with st.expander("Built-in literature set"):
    st.write(f"{len(literature)} structures with a measured MIC against "
             f"*Staphylococcus aureus*, from the published literature and ChEMBL. "
             f"The model was trained on {model.m['n_train']} of these records "
             f"({model.m['n_active']} active at the "
             f"{model.m['cutoff_ug_ml']:g} µg/mL cutoff).")
    st.write("Classes the model answers for, with their training support:")
    st.dataframe(pd.DataFrame([
        {"class": g, "records": model.m["group_support"][g],
         "active": model.m["group_active"][g]}
        for g in model.m["group_support"]], ), hide_index=True)
    st.caption("Lookup is by structure with stereochemistry ignored. Any "
               "methyl-branched compound is outside the domain, because the "
               "training set contains none.")
