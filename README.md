# Urban Tools

A web-based site-analysis toolkit for urban planning.

Urban Tools parses a land parcel's CAD (DXF) drawing and automatically computes:

- **Site conditions** from the red-line boundary (parcel area, edge classification)
- **Road setbacks** from paired road edges and road widths
- **Building-spacing envelopes** from neighbouring buildings
- **Sunlight analysis** over the site
- **The buildable envelope** — the intersection of all setback and spacing constraints

## Why

In detailed-control-plan and site-selection work, checking how much of a parcel is
actually buildable means manually overlaying setback rules, road widths, neighbour
spacing and sunlight requirements on CAD drawings. Urban Tools automates that
pipeline: one DXF in, a verified buildable envelope out.

## Layout

- `src/qiangpai/` — the geometry engine (DXF ingest, setback rules, sunlight, envelope)

This public snapshot contains the geometry engine. The web front end and the
full test suite are developed alongside it and are not included here.

## Recent work (Global Hack Week, Dec 2026)

Two bugs in the geometry engine were found and fixed, each verified with
per-edge measurements recomputed from the drawing geometry:

1. **Drawing-unit detection** — a DXF whose header declared millimetres while its
   coordinates were actually in metres made every area compute ~10⁶× too small.
   The reader now cross-checks the declared unit against the drawing's real scale.
2. **Road-edge pairing** — the pairing logic mistook a road centerline for the
   opposite road edge, halving the measured road width and under-setting the
   setback. Pairing now separates edge lines from centerlines by layer semantics.

## Tech

Python (geometry engine, ezdxf/shapely-style geometry).

## Note

Sample CAD case files are not included in this repository.
