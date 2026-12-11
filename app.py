"""
SECB3103 course app - main controller.

Run:  streamlit run app.py
"""
import importlib
import sys
import traceback
from pathlib import Path

import streamlit as st

STUDENT = "ZARIFF AZAM"
COURSE = "SECB3103 Bioinformatics II"
MODULES_DIR = Path(__file__).parent / "modules"
SECTION_ORDER = ["Labs", "Assignments"]

sys.path.insert(0, str(Path(__file__).parent))   # so modules can `import assignment1...`

st.set_page_config(page_title=COURSE, page_icon="🧬", layout="wide")


# ---------------------------------------------------------------------
# Module discovery
# ---------------------------------------------------------------------
def _error_page(name, err):
    def render():
        st.error(f"Module `{name}` failed to load, so this page is disabled.")
        st.code(err)
    return render


@st.cache_resource          # discover once per server start, not on every click
def discover_modules():
    found = []
    for path in sorted(MODULES_DIR.glob("*.py")):
        if path.name.startswith("_"):
            continue
        name = path.stem
        try:
            mod = importlib.import_module(f"modules.{name}")
            meta = dict(getattr(mod, "PAGE", {}))
            render = mod.render
        except Exception:
            meta, render = {}, _error_page(name, traceback.format_exc())
        found.append({
            "name": name,
            "title": meta.get("title", name.replace("_", " ").title()),
            "icon": meta.get("icon", "📄"),
            "section": meta.get("section", "Other"),
            "order": meta.get("order", 99),
            "description": meta.get("description", ""),
            "render": render,
        })
    return sorted(found, key=lambda m: (m["order"], m["name"]))


modules = discover_modules()


# ---------------------------------------------------------------------
# Home page
# ---------------------------------------------------------------------
def home():
    st.title(f"🧬 {COURSE}")
    st.caption(f"Course app · {STUDENT}")
    st.write("Choose a lab or assignment from the sidebar.")
    for m in modules:
        with st.container(border=True):
            st.markdown(f"**{m['icon']} {m['title']}**")
            if m["description"]:
                st.caption(m["description"])


# ---------------------------------------------------------------------
# Sidebar navigation
# ---------------------------------------------------------------------
pages = {"": [st.Page(home, title="Home", icon="🏠", url_path="home", default=True)]}
sections = sorted({m["section"] for m in modules},
                  key=lambda s: SECTION_ORDER.index(s) if s in SECTION_ORDER else 99)
for sec in sections:
    pages[sec] = [st.Page(m["render"], title=m["title"], icon=m["icon"], url_path=m["name"])
                  for m in modules if m["section"] == sec]

with st.sidebar:
    st.markdown(f"**{STUDENT}**  \n{COURSE}")

st.navigation(pages).run()
