# Changelog

## 0.1.6 (2026-12-24)

- A trajectory with a structure file of its own name (`md.xtc` and `md.gro`) is now
  shown with that file when the structure already open is from another folder. The open
  structure was used whenever its atom count was equal, so another system of the same
  size gave wrong elements, names and bonds. The coordinates were right.

## 0.1.5 (2026-12-14)

- Metadata release: added `CITATION.cff` naming Hiromichi Yokoyama as the sole author, so Zenodo archives the release with the correct creator. No functional changes.

## 0.1.4 (2026-12-14)

- Add the Zenodo concept DOI badge (10.5281/zenodo.25158972) to the README,
  so the shipped package carries it. No functional changes.

## 0.1.3 (2026-12-14)

- Metadata-only release to archive the plugin on Zenodo and mint a DOI for
  citation. No functional changes.
