import os
import subprocess
import sys

# In a process of its own: install() changes RDKit's logging for the whole process.
SCRIPT = """
from rdkit import Chem
from amdockvs.core import rdkit_log
from amdockvs.chemistry.pipeline import _lift

rdkit_log.about("lib.smi#7")
Chem.MolFromSmiles("C1CC")
rdkit_log.about(None)
Chem.MolFromSmiles("c1cccc1")

def bad(mol):
    Chem.MolFromSmiles("N1NN")
    return mol
mol = Chem.MolFromSmiles("CCO")
mol.SetProp("_AMDockID", "42")
_lift(bad)([mol])
"""


def test_rdkit_messages_go_to_the_file_with_their_molecule(tmp_path):
    env = dict(os.environ, AMDOCK_HOME=str(tmp_path))
    done = subprocess.run([sys.executable, "-c", SCRIPT], env=env, capture_output=True, text=True, timeout=120)
    assert done.returncode == 0, done.stderr
    assert "SMILES Parse Error" not in done.stderr  # not on the console any more
    text = (tmp_path / "logs" / "rdkit.log").read_text()
    assert "(lib.smi#7)" in text and "C1CC" in text
    assert "(-)" in text and "kekulize" in text  # no molecule said: untagged
    assert "(42)" in text and "N1NN" in text  # the prep chain tags by the molecule's id
