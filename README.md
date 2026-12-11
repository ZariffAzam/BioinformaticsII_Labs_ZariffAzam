# Zariff Azam - A24CS0217

```
app.py                  main controller: finds every page in modules/ and builds the sidebar
modules/                one file per page (plug-and-play)
  _template.py          copy this to add a new lab (files starting with _ are ignored)
  lab1_protein_retrieval.py
  lab2_sequence_alignment.py
  assignment1_conservation.py
assignment1/            Assignment 1 pipeline (Tasks 1-3) + tests + data/ cache
```

Run the app:            `streamlit run app.py`
Run the A1 pipeline:    `python -m assignment1.run_pipeline RAD51`   (from this folder, needs internet once)
Run the A1 tests:       `python assignment1/tests/test_alignment.py`

## Adding a page
1. Copy `modules/_template.py` to e.g. `modules/lab3_msa.py`.
2. Set `PAGE = {"title", "icon", "section", "order", "description"}` and write `render()`.
3. Restart Streamlit. The page appears in the sidebar, under its section, in `order`.

If a page's file has an error, only that page shows the error. The rest of the app keeps working.
