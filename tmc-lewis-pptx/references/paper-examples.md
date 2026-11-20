# Original-paper scheme style references

These observations come from visual inspection of the original article PDF pages in the local collection, not from title/abstract inference. Figures are not reproduced. The examples describe individual schemes; they do not establish a universal journal house style.

## 1. JACS: asymmetric radical azidation

Liu, W.; Pu, M.; et al. **Iron-Catalyzed Enantioselective Radical Carboazidation and Diazidation of α,β-Unsaturated Carbonyl Compounds.** *J. Am. Chem. Soc.* **2021**, *143*, 11856–11863. [DOI: 10.1021/jacs.1c05881](https://doi.org/10.1021/jacs.1c05881).

**Inspected:** Scheme 1, “Asymmetric Catalytic Azido-Functionalization of Alkenes,” printed p. 11857 (PDF page 2). Local source: `Wu Papers/031_2021_Iron_Catalyzed_Enantioselective_Radical/main.pdf`.

**Observed:** A white background, thin black bond skeletons, compact sans-serif chemical labels, and solid/hashed wedges for stereochemistry. Thin gray rectangular panel frames organize A–D. Azide groups are blue; selected metal labels and incoming/reacting groups are dark red. Panel C explicitly shows curved electron-flow arrows around metal–azide structures; small radical dots and formal charges are distinct from bonds. Ordinary structure bonds remain lines, not arrows. Broad horizontal reaction arrows separate substrate, intermediate, and product.

**Useful adaptation:** Keep the molecular skeleton quiet and use a small, consistent accent palette for the chemically discussed atoms/groups. Keep electron-flow arrows, reaction arrows, and any renderer-specific directed coordination arrows as separate semantic objects. Do not infer bond type or formal charge from color.

## 2. Angewandte: ruthenium hydroborative cyclization

Tan, Y.-X.; Li, S.; Song, L.; Zhang, X.; Wu, Y.-D.; Sun, J. **Ruthenium-Catalyzed Geminal Hydroborative Cyclization of Enynes.** *Angew. Chem. Int. Ed.* **2022**, *61*, e202204319. [DOI: 10.1002/anie.202204319](https://doi.org/10.1002/anie.202204319).

**Inspected:** Scheme 1, “Transition-metal-catalyzed hydroborative cyclization of enynes,” article page 2 of 9 (PDF page 2). Local source: `Wu Papers/024_2022_Ruthenium_Catalyzed_Geminal_Hydroborativ/main.pdf`.

**Observed:** Two stacked panels are separated by a thin dotted horizontal rule. Black skeletal formulas share a consistent scale. Blue identifies H/B-containing groups; magenta marks the Ru catalyst cue and question marks. A pale cyan rounded rectangle singles out the proposed Ru-carbene intermediate. Reaction arrows are straight, with right-angle pathway connectors in the lower panel; short italic step descriptions sit beside/below them. The intermediate uses an explicit `[Ru]` text abbreviation and an ordinary drawn metal–carbon double-bond depiction, rather than a directional coordination arrow.

**Useful adaptation:** Use panel headings and restrained background highlighting to explain a pathway. A compact, explicitly declared ligand/metal abbreviation is acceptable for a conceptual overview; an atom-resolved Lewis export must preserve its actual atoms and bond semantics instead of silently replacing them with `[Ru]`.

## 3. JACS: rhodium C–H silylation

Zhang, L.; An, K.; Wang, Y.; et al. **A Combined Computational and Experimental Study of Rh-Catalyzed C–H Silylation with Silacyclobutanes: Insights Leading to a More Efficient Catalyst System.** *J. Am. Chem. Soc.* **2021**, *143*, 3571–3582. [DOI: 10.1021/jacs.0c13335](https://doi.org/10.1021/jacs.0c13335).

**Inspected:** Scheme 1, “Transformations of SCBs,” printed p. 3571 (PDF page 1). Local source: `Wu Papers/026_2021_A_Combined_Computational_and_Experimenta/main.pdf`.

**Observed:** A compact central SCB drawing in a pale cyan box branches to five surrounding transformation/product examples. Thin gray rounded boxes enclose products. Si-containing portions are blue; selected partner fragments/substituents are magenta. Black straight arrows and orthogonal connectors carry reaction labels; annotations are kept outside the molecular drawings. The scheme uses conventional skeletal rings and abbreviated substituents rather than atom numbering. The separate graphical abstract on the same page also shows a Rh–H catalytic cycle, but it is not Scheme 1 and should not be cited as such.

**Useful adaptation:** Provide a clean overview layout with white space and labels outside structures. Preserve explicit scientific payload separately from the chosen overview layout: arbitrary charge, atom-index, and bond-order labels should be optional overlays, never inferred from this publication's decorative color coding.

## Implementation implications

- Favor white backgrounds, consistent bond widths and molecular scale, compact readable labels, and explicit stereochemical wedges when supplied by the source.
- Use color to support an explanation; preserve element, charge, multiplicity, and bond semantics independently.
- Keep molecule geometry editable as individual drawing objects. Keep reaction/pathway arrows, curved electron-flow arrows, and directed donor→acceptor bonds distinct.
- Treat pale boxes, panel dividers, abbreviations, and titles as optional composition choices. These schemes are visual references, not permission to invent chemical annotations or to copy published figure artwork.
