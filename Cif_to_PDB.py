from pathlib import Path
import os
from pdbecif.mmcif_io import MMCIF2Dict
from typing import Union, Any
import logging
import sys


log = logging.getLogger(__name__)


def get_cif_dict(
        cif_name: Union[str, Path]
        ) -> Union[dict[str, dict[str, Any]], None]:
    """
    Convert cif file to dict.

    Parameters
    ----------
    cif_name : str or Path
        cif filename

    Returns
    -------
    cif_dict : dict
        cif dictionary
    """
    mmcif_dict = MMCIF2Dict()
    cif_dict = mmcif_dict.parse(cif_name)
    return cif_dict


def convert_cif_to_pdb(
        cif_fname: Union[str, Path],
        pdb_fname: str,
        ) -> list[Path]:
    """
    Converts a cif file into a pdb file for each chain matching the uniprot_id

    Parameters
    ----------
    cif_fname : str or Path
        input cif file
    pdb_id : str
        PDB ID
    uniprot_id : str
        uniprot ID to be used

    Returns
    -------
    out_pdb_fnames : list
        list of pdb filenames
    """
    cif_dict = get_cif_dict(cif_fname)
    pdb_id = list(cif_dict.keys())[0]
    print(pdb_id)
    # FIXME: `cif_dict` can be None, so we should add a check here (?)
    assert cif_dict is not None

    ats_dict = cif_dict[pdb_id]["_atom_site"]
    pdb_lines = []
    occupancies = ats_dict.get("occupancy")
    if occupancies is None:
        log.warning(
            "CIF %s has no atom_site occupancy values; using 1.00 for all atoms",
            cif_fname,
        )
    # iterating over the atomsite_dict
    for atomidx in range(len(ats_dict["group_PDB"])):
        atom_keyword = ats_dict["group_PDB"][atomidx]
        atom_id = int(ats_dict["id"][atomidx])
        resid = ats_dict["label_seq_id"][atomidx]
        atom_symbol = ats_dict["type_symbol"][atomidx]
        chain = ats_dict["auth_asym_id"][atomidx]
        model_id = int(ats_dict["pdbx_PDB_model_num"][atomidx])
       # given the valuse of these variables, check if we have to
       
        # literal data
        atom_name = ats_dict["label_atom_id"][atomidx]
        alt_id = " "
        resname = ats_dict["label_comp_id"][atomidx]
        
        x = "{:.3f}".format(float(ats_dict["Cartn_x"][atomidx]))
        y = "{:.3f}".format(float(ats_dict["Cartn_y"][atomidx]))
        z = "{:.3f}".format(float(ats_dict["Cartn_z"][atomidx]))
        occ = "{:.2f}".format(
            float(occupancies[atomidx]) if occupancies is not None else 1.00
        )
        bfactor = "{:.2f}".format(
            float(ats_dict["B_iso_or_equiv"][atomidx])
        )
        # creating new line
        new_line = (
            f"{atom_keyword}  {atom_id:>5}  {atom_name:<3}{alt_id:<1}"
            f"{resname:<3} {chain}{resid:>4} "  # removed ins_code
            f"{x:>11}{y:>8}{z:>8}{occ:>6}{bfactor:>6}"
            f"{os.linesep}"
        )
        pdb_lines.append(new_line)
    # write files
    with open(pdb_fname, "w") as wfile:
        for new_line in pdb_lines:
            wfile.write(new_line)


def main(input_cif_fpath: str) -> None:
    cif_fname = Path(input_cif_fpath)
    # name the pdb file as the cif but with the pdb extension
    output_pdb = cif_fname.with_suffix(".pdb")
    print(f"writing pdb file to {output_pdb}")
    convert_cif_to_pdb(cif_fname,output_pdb)


def maincli() -> None:
    main(sys.argv[1])


if __name__ == "__main__":
    maincli()