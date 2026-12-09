# Code S1 of Shirinifard et al. (2009)

The CompuCell3D 3.3.1 configuration and Python scripts published as supporting
information *Code S1* of

> A. Shirinifard, J. S. Gens, B. L. Zaitlen, N. J. Popławski, M. Swat, J. A. Glazier,
> "3D multi-cell simulation of tumor growth and angiogenesis", *PLoS ONE* **4**(10),
> e7190 (2009), doi:10.1371/journal.pone.0007190.

The article and its supporting information are distributed under the Creative Commons
Attribution License (CC BY), which permits unrestricted use, distribution and
reproduction provided the original authors and source are credited. The files are
copied here unmodified, except that the initial condition
`TumorVasc3D_180x180x180_08052009_01_45_36.txt` lives at
`projects/shirinifard-2009/TumorVasc3D_180x180x180.pif` (byte-identical).

| File | Contents |
|---|---|
| `XML_Template_TumorVasc3D_Movie_08052009_01_45_36.xml` | Lattice, energies, fields, links, chemotaxis |
| `angio_growth_08052009_01_45_36.py` | Main script: mitosis volumes, steppable thresholds |
| `angio_growth_steppables_08052009_01_45_36.py` | Growth, hypoxia, necrosis and neovascular growth |
| `angio_growth_plugins_08052009_01_45_36.py` | Mitosis: daughter types and targets |

`projects/shirinifard-2009/*.yaml` convert these values one by one; each value carries
its provenance tag.
