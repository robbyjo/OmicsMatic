"""Deterministic artificial BED controls for randomized PCA."""
import hashlib


def artificial(folder, n=1024, m=1100):
    folder.mkdir()
    assert n % 4 == 0 and n > 0 and m > 0
    # Independent bits form two artificial alleles. BED encodes 0/1/2 counted copies as 3/2/0.
    raw = hashlib.shake_256(b"OmicsMatic randomized PCA control 1").digest(n*m//4)
    code = (3, 2, 2, 0)
    lut = bytes(sum(code[(x >> shift) & 3] << shift for shift in range(0, 8, 2)) for x in range(256))
    (folder / "panel.bed").write_bytes(b"\x6c\x1b\x01" + raw.translate(lut))
    ids = [f"F{i}\tI{i}" for i in range(1, n+1)]
    (folder / "panel.fam").write_bytes("".join(f"{key}\t0\t0\t1\t-9\n" for key in ids).encode())
    (folder / "panel.bim").write_bytes("".join(f"1\tV{j}\t0\t{j}\tA\tC\n" for j in range(1, m+1)).encode())
    (folder / "samples.tsv").write_bytes(("fid\tiid\tfit\tfrequency_reference\n" +
                                          "".join(f"{key}\tyes\tyes\n" for key in ids)).encode())
    (folder / "variants.txt").write_bytes("".join(f"V{j}\n" for j in range(1, m+1)).encode())
