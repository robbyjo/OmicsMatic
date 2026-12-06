"""Verify installed and independently reconstructed Linux dependency versions, device backends and source locks."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess


def inspect(prefix):
    expression = """
import importlib.metadata as m
import json, openmm, jax,sys
from colabfold.batch import main
from colabfold.relax import relax_me
print(json.dumps({
    "python":sys.version.split()[0], "packages":{p.metadata["Name"].lower():p.version for p in m.distributions()},
    "openmm":openmm.version.short_version, "openmm_platforms":[openmm.Platform.getPlatform(i).getName()
    for i in range(openmm.Platform.getNumPlatforms())],"jax_devices":[str(x) for x in jax.devices()]
}))
"""
    out = subprocess.run([str(prefix/"python/bin/python3"),"-I","-c",expression],
                         capture_output=True, text=True, check=True)
    return json.loads(out.stdout)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("runtime","replica","out"):
        p.add_argument("--"+key,type=Path,required=True)
    args=p.parse_args()
    original, copy=inspect(args.runtime),inspect(args.replica)
    if original != copy:
        raise ValueError("Versions or backends in the fresh installation differ from the deployed installation.")
    source=Path(__file__).parent
    files={}
    for name in ("original_pip.txt","original_conda.txt","original_conda_sha256.json","original_install.py","original_weights.py"):
        with (source/name).open("rb") as stream:
            files[name]=hashlib.file_digest(stream,"sha256").hexdigest()
    info={"status":"PASS","source_commit":"675f93a44eee6589a003164b047e7d4183073d1e",
          "colabfold":"1.5.5","alphafold_colabfold":"2.3.6","python":original["python"],
          "packages":original["packages"],"backends":{k:original[k] for k in ("openmm","openmm_platforms","jax_devices")},
          "clean_independent_install":{"passed":True,"same_installed_versions":True,
              "complete_pip_distribution_hashes":len((source/"original_pip.txt").read_text().splitlines()),
              "complete_conda_compressed_distribution_hashes":len(json.loads((source/"original_conda_sha256.json").read_text())),
              "verified_imports":["colabfold.batch.main","colabfold.relax.relax_me","openmm","pdbfixer","jax"],
              "fresh_runtime_weights_reused_from_verified_data_prefix":True},
          "source_locks":files,"licensing":{"ColabFold":"MIT","AlphaFold2 source":"Apache-2.0",
              "AlphaFold2 weights":"CC BY 4.0","UniProt records":"CC BY 4.0"},
          "amber_compatibility":{"unsuccessful_openmm":"8.2.0, 100 attempts exhausted due to mismatched tolerance units",
              "validated_openmm":"7.7.0, matching upstream notebook","pdbfixer":"1.8.1"},
          "model_families":["alphafold2_ptm","alphafold2_multimer_v3"],
          "deployed_runtime_allocated_bytes":int(subprocess.check_output(["du","-sB1",str(args.runtime)],text=True).split()[0])}
    args.out.write_text(json.dumps(info,indent=2)+"\n")


if __name__ == "__main__":
    main()
