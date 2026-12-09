#!/usr/bin/env python3
"""Inputs of the CompuCell3D cross-check of the vessel walls (see README.md).

Writes, into OUT_DIR, a cube of the PIF of Code S1 (side L from offset O, CompuCell3D's
PIF format) and, for each case, a CompuCell3D 4.10 XML and a TissueSim project:

* a0: contact, volume and surface only;
* a1: a0 + the chemotaxis of endothelial cells to VEGF1 (and its solver);
* a2: a1 + the elastic links (Code S1 in full, without the tumour's fields),
  with TissueSim's links formed once (`update: fixed`);
* a2c: a2 with TissueSim's links following CompuCell3D's tracker
  (`update: compucell3d`).

The XML is Code S1's, with its per-cell targets (set by the steppable's start()) given
per type; the oxygen and VEGF2 fields are left out (they act on tumour cells only in
the first days). The TissueSim projects are stage A's, cut to the cube.

    python3 make_inputs.py OUT_DIR [L=90] [O=45]

Needs PyYAML.
"""

import copy
import re
import sys
from pathlib import Path

import yaml

HERE = Path(__file__).resolve().parent
STUDY = HERE.parent
ROOT = STUDY.parents[2]
PIF = ROOT / "projects/shirinifard-2009/TumorVasc3D_180x180x180.pif"
XML = STUDY / "source/XML_Template_TumorVasc3D_Movie_08052009_01_45_36.xml"
PROJECT = ROOT / "projects/shirinifard-2009/shirinifard-2009-no-angiogenesis.yaml"

VOLUME = """<Plugin Name="Volume">
      <VolumeEnergyParameters CellType="Normal" TargetVolume="33" LambdaVolume="10"/>
      <VolumeEnergyParameters CellType="Hypoxic" TargetVolume="33" LambdaVolume="10"/>
      <VolumeEnergyParameters CellType="Necrotic" TargetVolume="33" LambdaVolume="10"/>
      <VolumeEnergyParameters CellType="ActiveNeovascular" TargetVolume="60" LambdaVolume="13"/>
      <VolumeEnergyParameters CellType="Vascular" TargetVolume="60" LambdaVolume="13"/>
      <VolumeEnergyParameters CellType="InactiveNeovascular" TargetVolume="60" LambdaVolume="13"/>
   </Plugin>"""
SURFACE = """<Plugin Name="Surface">
      <SurfaceEnergyParameters CellType="Normal" TargetSurface="90" LambdaSurface="2"/>
      <SurfaceEnergyParameters CellType="Hypoxic" TargetSurface="90" LambdaSurface="2"/>
      <SurfaceEnergyParameters CellType="Necrotic" TargetSurface="90" LambdaSurface="0"/>
      <SurfaceEnergyParameters CellType="ActiveNeovascular" TargetSurface="150" LambdaSurface="3"/>
      <SurfaceEnergyParameters CellType="Vascular" TargetSurface="150" LambdaSurface="3"/>
      <SurfaceEnergyParameters CellType="InactiveNeovascular" TargetSurface="150" LambdaSurface="3"/>
   </Plugin>"""


def main():
    out = Path(sys.argv[1])
    side = int(sys.argv[2]) if len(sys.argv) > 2 else 90
    offset = int(sys.argv[3]) if len(sys.argv) > 3 else 45
    out.mkdir(parents=True, exist_ok=True)

    lines = []
    for line in PIF.read_text().splitlines():
        p = line.split()
        if len(p) < 8 or not p[0].isdigit():
            continue
        x, y, z = (int(p[k]) - offset for k in (2, 4, 6))
        if all(0 <= c < side for c in (x, y, z)):
            lines.append(f"{p[0]}\t{p[1]}\t{x}\t{x}\t{y}\t{y}\t{z}\t{z}\n")
    (out / "crop.piff").write_text("".join(lines))

    xml = XML.read_text()
    xml = xml.replace('x="180" y="180" z="180"', f'x="{side}" y="{side}" z="{side}"')
    xml = xml.replace("<Steps>100000</Steps>", "<Steps>1000</Steps>")
    xml = xml.replace('Motility="`100"', 'Motility="100"')
    xml = xml.replace('<Plugin Name="VolumeLocalFlex"/>', VOLUME)
    xml = xml.replace('<Plugin Name="SurfaceLocalFlex"/>', SURFACE)
    xml = re.sub(
        r'\s*<ChemicalField  Source="KernelDiffusionSolver"  Name="VEGF2">.*?</ChemicalField>',
        "",
        xml,
        flags=re.S,
    )
    xml = re.sub(r'<Steppable Type="KernelDiffusionSolver" >.*?</Steppable>', "", xml, flags=re.S)
    xml = re.sub(r'<Plugin Name="PlayerSettings">.*?</Plugin>', "", xml, flags=re.S)
    xml = xml.replace('<Steppable Type="PIFDumper" Frequency="100">', '<Steppable Type="PIFDumper" Frequency="250">')
    xml = xml.replace("TumorVasc3D_180x180x180_08052009_01_45_36.txt", "crop.piff")

    base = yaml.safe_load(PROJECT.read_text())
    for name, chemotaxis, links, update in (
        ("a0", False, False, None),
        ("a1", True, False, None),
        ("a2", True, True, "fixed"),
        ("a2c", True, True, "compucell3d"),
    ):
        x = xml.replace("<PIFName>TumorVasc3D_180x180x180</PIFName>", f"<PIFName>{name}</PIFName>")
        if not chemotaxis:
            x = re.sub(r'<Plugin Name="Chemotaxis">.*?</Plugin>', "", x, flags=re.S)
        if not links:
            x = re.sub(
                r'<Plugin Name="PlasticityTracker">.*?</Plugin>\s*<Plugin Name="PlasticityEnergy">.*?</Plugin>',
                "",
                x,
                flags=re.S,
            )
        if name != "a2c":  # a2c is TissueSim only: CompuCell3D's run is a2
            (out / f"{name}.xml").write_text(x)

        p = copy.deepcopy(base)
        s = p["simulation"]
        s["width"] = s["height"] = s["depth"] = side
        s["initialization"]["pif"] = "crop.piff"
        if not chemotaxis:
            s.pop("chemotaxis")
        if links:
            s["links"]["update"] = update
        else:
            s.pop("links")
        (out / f"{name}.yaml").write_text(yaml.safe_dump(p, sort_keys=False))
    print(f"{len(lines)} sites in the {side}³ cube; wrote {out}")


if __name__ == "__main__":
    main()
