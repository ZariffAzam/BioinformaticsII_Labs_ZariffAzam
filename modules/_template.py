"""
Template for a new page. To add one:
  1. Copy this file into modules/ under a new name, e.g. lab3_msa.py (no leading underscore).
  2. Edit PAGE and render().
  3. Restart streamlit. It appears in the sidebar automatically.
"""
import streamlit as st

PAGE = {
    "title": "Lab N: Title",
    "icon": "🧪",
    "section": "Labs",          # "Labs" or "Assignments" (any other name makes a new group)
    "order": 99,                # position in the sidebar
    "description": "One line shown on the home page.",
}


def render():
    st.header(PAGE["title"])
    st.write("Page content goes here.")
