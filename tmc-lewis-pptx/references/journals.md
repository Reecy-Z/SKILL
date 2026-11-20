# Drawing chemical structures for manuscripts

These profiles cover structure figures and schemes in the main manuscript. Use the target journal's separate instructions for graphical abstracts, covers and other artwork. The sources below were checked on 20 November 2026.

## JACS

At final reproduction size, a one-column graphic can be up to 240 pt wide. A two-column graphic spans 300–504 pt. The maximum depth is 660 pt including the caption. Allow 12 pt per caption line. Lettering must reach 4.5 pt and lines must be at least 0.5 pt. Helvetica or Arial is recommended. For chemical structures the journal recommends a drawing program such as ChemDraw. [JACS Author Guidelines, Appendix 2](https://researcher-resources.acs.org/publish/author_guidelines?coden=jacsat)

The JACS profile uses the ACS settings published by *ACS Catalysis* as its drawing defaults. These include a 14.4 pt reference bond, 0.6 pt ordinary lines, 2 pt bold lines, 18% multiple-bond spacing, 2.5 pt hash spacing, 1.6 pt label clearance and 10 pt Arial labels. Use the 120° convention for unconstrained organic chains and preserve the source geometry for rings, coordination and perspective. [ACS Catalysis author guidelines, chemical structures](https://researcher-resources.acs.org/publish/author_guidelines?coden=accacs)

Export with `--journal jacs`. The results are an editable PPTX and a vector PDF at its intended placement size. Choose `--columns 2` for two-column art. Set `--caption-lines N` to the actual line allowance when known (default 2). Add the caption and figure or scheme number in the manuscript.

## ACS Catalysis

Use `--journal acs-catalysis` for this journal's specified ACS drawing settings described above. Its artwork checklist calls for lettering of at least 8 pt. This profile checks that threshold and applies the column and caption limits common to the two ACS journals. It delivers a native editable CDX alongside the PPTX and print-size PDF. [ACS Catalysis author checklist and graphics guidelines](https://researcher-resources.acs.org/publish/author_guidelines?coden=accacs)

## Angewandte Chemie International Edition

Allow up to 8.4 cm for one column or 17.8 cm for two columns. Aim for 7–8 pt lettering in the finished artwork and use a consistent sans-serif face. Supply structures in native ChemDraw CDX format and embed the editable structures in the manuscript as directed. Number compounds consistently through the paper, define abbreviations and use consistent forms such as Me and Ph. Use primes or superscripts for R-group designations, e.g. R′ or R¹, and make the origin of each stereochemical wedge or hash unambiguous. [Angewandte graphics guidelines](https://onlinelibrary.wiley.com/page/journal/15213773/homepage/graphics-guidelines) · [Notice to Authors](https://onlinelibrary.wiley.com/page/journal/15213773/homepage/notice-to-authors)

Export with `--journal angew`. The native CDX uses the drawing settings from the journal's ChemDraw stationery, including 17 pt reference bonds, 0.75 pt ordinary lines and 12 pt Arial labels. The PPTX and vector PDF use 62.5% of these authoring dimensions, giving 7.5 pt atom labels. This scale is the profile's choice within the publisher's range. When placing the CDX, match the bond and label sizes in the PDF proof. Use `--compound-number 12a` for a known manuscript number. For `--side both`, place the actual numbers in each endpoint's `compound_number` field. Check numbering and abbreviation definitions against the full manuscript. [Official Angewandte ChemDraw stationery](https://onlinelibrary.wiley.com/pb-assets/assets/vch/angew-cds-1553091522227.zip)

## Verification

The renderer checks the exported PDF at physical size, including column width, lettering, painted strokes, embedded fonts and raster content. Every CDX is read back to verify its atom identities, bond endpoints, orders and template dimensions. Read the actual PDF font names in the output report. The editable files request Arial. If the export host substitutes another face, inspect the proof for superscripts, charge signs and the TS double dagger. If the structure exceeds a limit, rearrange it or choose a permitted wider layout. Verify the placed artwork again if the manuscript editor rescales it. When color conveys a chemical distinction, also encode it with a label, symbol or line pattern.

Compare the final picture with the cited source. In a transition state, retain the transferring atom, distinguish partial contacts from assigned full bonds, and keep the source's charge, spin label and ‡ distinct. Where an author provides only a schematic, keep its aliases and identify it as such in the notes. For an adaptation, supply the source credit and check the permissions applicable to that figure.

For a source-drawn aromatic circle, the CDX stores the original chemical bond orders, editable perimeter graphics and a closed editable curve. Keeping the secondary strokes out of view relies on the reader honoring the visibility attribute of the underlying bonds. Check this display in the target ChemDraw version, and reposition the separate graphics if you move ring atoms. The vector PDF provides the appearance verified at export.
