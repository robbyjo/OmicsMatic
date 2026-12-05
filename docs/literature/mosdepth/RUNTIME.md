# Original mosdepth runtimes

The Java coverage command runs locally. The original-comparison scripts use the MIT-licensed official Linux x86-64 binaries from mosdepth releases 0.3.3, 0.3.5 and 0.3.11. Each version has its own private installation directory. The probe verifies the full executable size, SHA-256 and exact version banner. [Release 0.3.3](https://github.com/brentp/mosdepth/releases/tag/v0.3.3) · [Release 0.3.5](https://github.com/brentp/mosdepth/releases/tag/v0.3.5) · [Release 0.3.11](https://github.com/brentp/mosdepth/releases/tag/v0.3.11)

| Release | Upstream source commit | Official binary SHA-256 |
| --- | --- | --- |
| 0.3.3 | `be00d6fb24b0db0c653aa492b7702b7540f587ce` | `59d302d60037763d632ce7e5daa1300058d92a4eea92637b6f40047d0b1c56fd` |
| 0.3.5 | `1bfeaa2891af6ce976e389ffb86bfe4112cb4215` | `e3b5bea634ffdc3ee525d9644d0f25eaf29599a60f22240a3c3bd0172a023784` |
| 0.3.11 | `e065a5f38ad6ff6c612a63d32f82fcfb6c00915d` | `4564b69249f03cb5ccb2bb04a8b4723293c86b9c9183cf40c50711e5003cdef2` |

From the OmicsMatic source root, install the versions needed for a historical comparison.

```sh
for v in 0.3.3 0.3.5 0.3.11; do
  python3 -B tools/literature/mosdepth/setup_runtime.py --version "$v" --install --download
  python3 -B tools/literature/mosdepth/setup_runtime.py --version "$v"
done
```

Each original executable is available at `$HOME/.local/opt/omicsmatic/mosdepth/<version>/bin/mosdepth`. Use `--home` to select another installation directory. To work offline, restore the released binary from its generation in the source receipt and use `--install --file <executable>` in place of `--install --download`. The source checks use Python 3.11 or newer and samtools; the Linux validation used samtools 1.19.2. [Source files and exact-generation restoration](REFERENCE-GCS.json) · [Original calibration](ORIGINAL.md)

**SKIP3** identifies an unavailable binary or an unsupported operating system or architecture. Run setup on an x86-64 Linux machine or use an existing verified installation. **FAIL2** identifies a checksum, size, release-banner or execution failure. Restore the official binary into a new installation directory and retry. These setup outcomes do not change the Java coverage algorithm.
