# Body Health Map

Interactive 3D human body that lights up the areas affected by a member's ICD-10-CM diagnosis codes and CPT procedure codes.

**Live page:** https://mttgbsn.github.io/Bodymemjourney/

- `index.html` is the whole app in one file. It loads three.js from jsDelivr.
- Load codes through the panel, or in the address: `#codes=E11.65:moderate,I10:mild,M17.11,27447`
- `src/` holds the readable source of the built-in fallback body (already embedded in `index.html`).

## Clinical pathways

Diagnosis codes with a matching pathway show a draft pathway card (who enters, first line, escalation, advanced care, what to avoid). These are compiled from public guidelines, are not treatment advice, and have not been reviewed by a clinician. Each card states how far its source was verified.

## 3D anatomy and attribution

The page downloads the anatomical model at runtime from the [Acu361](https://github.com/Elwyn921/Acu361) project (data CC BY-SA 4.0), which adapts:

- Z-Anatomy - The libre 3D atlas of anatomy - CC-BY-SA 4.0
- BodyParts3D - The Database Center for Life Science - CC-BY-SA 2.1 Japan

The female view (Male/Female switch, or `&sex=F` in the address) uses the same detailed anatomy. The body surface is reshaped into a female figure, male reproductive structures are removed, and illustrative female reproductive organs and breast glands are added. Where they can be downloaded, the uterus, ovaries and fallopian tubes are replaced by the [HuBMAP Human Reference Atlas 3D reference organs](https://apps.humanatlas.io/kg-explorer/?do=ref-organ) (Visible Human Female; Kristen Browne and Heidi Schlehlein; CC BY 4.0), repositioned to fit.

In both views, organs are replaced where possible by scanned organs from the [HuBMAP Human Reference Atlas 3D Reference Object Library](https://apps.humanatlas.io/kg-explorer/?do=ref-organ) (CC BY 4.0), resized and repositioned to fit: heart, lungs, liver, kidneys, pancreas, spleen, bladder, ureters, intestines, trachea, thymus, brain, prostate and, for the female view, mammary gland. Add `&hra=off` to the address to turn this off.

If a model cannot be downloaded, the page falls back to a simpler built-in body.

Illustrative visualization only. Not a diagnostic tool. CPT descriptors are not included (licensed by the AMA).
