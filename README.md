# Body Health Map

Interactive 3D human body that lights up the areas affected by a member's ICD-10-CM diagnosis codes and CPT procedure codes.

**Live page:** https://mttgbsn.github.io/Bodymemjourney/

- `index.html` is the whole app in one file. It loads three.js from jsDelivr.
- Load codes through the panel, or in the address: `#codes=E11.65:moderate,I10:mild,M17.11,27447`
- `src/` holds the readable source of the built-in fallback body (already embedded in `index.html`).

## 3D anatomy and attribution

The page downloads the anatomical model at runtime from the [Acu361](https://github.com/Elwyn921/Acu361) project (data CC BY-SA 4.0), which adapts:

- Z-Anatomy - The libre 3D atlas of anatomy - CC-BY-SA 4.0
- BodyParts3D - The Database Center for Life Science - CC-BY-SA 2.1 Japan

The female view (Male/Female switch, or `&sex=F` in the address) uses the same detailed anatomy with male reproductive structures removed and schematic female reproductive organs and breast glands added. Its body surface is the HuBMAP Human Reference Atlas *3D Reference Organ Set for Female* by Kristen Browne and Heidi Schlehlein (CC BY 4.0, rescaled), from the compressed copy in [gunout/atlas-human](https://github.com/gunout/atlas-human).

If a model cannot be downloaded, the page falls back to a simpler built-in body.

Illustrative visualization only. Not a diagnostic tool. CPT descriptors are not included (licensed by the AMA).
