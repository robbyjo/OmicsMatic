/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.JsonParser;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.zip.ZipInputStream;

/** IntOGen v2023 HotMAPS. A serial launcher runs the original scripts on a private SQLite copy. */
final class IntogenHotmaps {
    private IntogenHotmaps() {}
    static final String HELP = """
        intogen hotmaps-prepare --vep PARSED.tsv --chain hg38ToHg19.over.chain.gz --out NEW
        intogen hotmaps-correct --hotspots hotspots.tsv --mupit COHORT.maf.mupit --out NEW
        intogen hotmaps-original (--mutations COHORT.in.maf | --vep PARSED.tsv --chain hg38ToHg19.over.chain.gz)
            --cohort NAME --datasets INTOGEN_DATASETS --hg19 CHROMOSOME_TEXT_DIR --signature FILE.json
            --python PYTHON2 --seed N [--timeout-seconds N] --out NEW
        Supply prefiltered variants. The upstream correction omits the last sorted residue group.
        See docs/literature/intogen/HOTMAPS.md for prerequisites, warnings and validation.
        """;
    private static final String SOURCE = "25164c0b421770e2ea618c0a6da3a0f8449ddb7c2efc864e67d9486701943166";
    private static final String MAF = "Hugo_Symbol\tChromosome\tStart_Position\tEnd_Position\tReference_Allele"
            + "\tTumor_Seq_Allele2\tTumor_Sample_Barcode\tVariant_Classification\tTranscript_ID\tHGVSp_Short";
    private static final List<String> REQUIRED = List.of("hotmaps/mupit_database.db",
            "hotmaps/fully_described_pdb_info.txt", "hotmaps/coordinates.txt.gz", "liftover/hg19ToHg38.over.chain.gz");

    private static void extract(Path work, String name) throws IOException {
        try (var input = IntogenHotmaps.class.getResourceAsStream("/org/jlinalg/omics/intogen/" + name)) {
            if (input == null) throw new IOException("Missing packaged HotMAPS source " + name);
            Files.copy(input, work.resolve(name));
        }
    }

    static void unpack(Path work) throws IOException {
        extract(work, "hotmaps_driver.py");
        extract(work, "hotmaps_v2023.zip");
        Path zip = work.resolve("hotmaps_v2023.zip");
        if (!SOURCE.equals(FollowupSupport.hash(zip))) throw new IOException("Unexpected HotMAPS source digest");
        Path root = Files.createDirectory(work.resolve("v2023"));
        try (var entries = new ZipInputStream(Files.newInputStream(zip))) {
            for (var entry = entries.getNextEntry(); entry != null; entry = entries.getNextEntry()) {
                Path dest = root.resolve(entry.getName()).normalize();
                if (!dest.startsWith(root)) throw new IOException("Invalid HotMAPS source path");
                Files.createDirectories(dest.getParent());
                Files.copy(entries, dest);
            }
        }
    }

    private static Path directory(Map<String,String> opts, String key) throws IOException {
        Path path = Path.of(FollowupSupport.required(opts, key)).toAbsolutePath().normalize();
        if (!Files.isDirectory(path)) throw new NoSuchFileException("--" + key + " " + path);
        return path;
    }

    private static Map<String,String> hashes(Path datasets) throws IOException {
        var files = new LinkedHashMap<String,String>();
        for (String name : REQUIRED) {
            Path path = datasets.resolve(name);
            if (!Files.isRegularFile(path)) throw new NoSuchFileException("Missing reference " + path);
            files.put(name, FollowupSupport.hash(path));
        }
        return files;
    }

    static int checkMaf(Path path) throws IOException {
        int n = 0;
        try (var in = Files.newBufferedReader(path)) {
            if (!MAF.equals(in.readLine())) throw new IOException("Expected the ten IntOGen HotMAPS MAF columns");
            for (String line; (line = in.readLine()) != null;) {
                String[] r = line.split("\t", -1);
                // The original scripts interpolate identifiers and positions into SQLite queries.
                if (r.length != 10 || !r[0].matches("[A-Za-z0-9_.@-]+") || !r[1].matches("[A-Za-z0-9_.-]+")
                        || !r[2].matches("[1-9][0-9]*") || !r[2].equals(r[3]) || !r[4].matches("[ACGT]")
                        || !r[5].matches("[ACGT]") || r[6].isBlank() || r[6].contains(";") || line.contains("\"")
                        || r[7].isBlank() || r[8].isBlank() || r[9].isBlank())
                    throw new IOException("Invalid HotMAPS MAF fields. Check symbols, single-base positions, samples and transcripts");
                if (r[7].equals("Missense_Mutation")) n++;
            }
        }
        return n;
    }

    private static Map<String,Object> stats(Map<String,Object> values) {
        var clean = new LinkedHashMap<>(values);
        clean.remove("warnings");
        return clean;
    }

    static void signature(Path path) throws IOException {
        var contents = JsonParser.parseString(Files.readString(path)).getAsJsonObject();
        double sum = 0;
        for (var entry : contents.entrySet()) {
            String key = entry.getKey();
            if (!key.matches("[ACGT]{3}>[ACGT]") || key.charAt(1) == key.charAt(4)
                    || !entry.getValue().getAsJsonPrimitive().isNumber())
                throw new IOException("Expected a JSON object of triplet>alternate weights such as CCC>T");
            double value = entry.getValue().getAsDouble();
            if (!Double.isFinite(value) || value < 0) throw new IOException("Invalid HotMAPS weight for " + key);
            sum += value;
        }
        if (!Double.isFinite(sum) || sum <= 0) throw new IOException("Supply a signature with positive total weight");
    }

    static Map<String,Object> run(String op, Map<String,String> opts, Map<String,Object> manifest,
                                  Path work, Path products, IntogenOriginal original) throws Exception {
        manifest.put("upstream_commit", IntogenSource.COMMIT);
        var warnings = new ArrayList<String>();
        var report = new LinkedHashMap<String,Object>();
        report.put("warnings", warnings);
        if (op.equals("hotmaps-correct")) {
            report.put("correction", stats(IntogenHotmapsCorrection.run(IntogenCli.file(opts, "hotspots"),
                    IntogenCli.file(opts, "mupit"), products.resolve("corrected.tsv"), warnings)));
            return report;
        }
        boolean prepare = op.equals("hotmaps-prepare");
        String name = prepare ? "cohort" : FollowupSupport.required(opts, "cohort");
        if (!name.matches("[A-Za-z][A-Za-z0-9_-]*") || name.equals("REF"))
            throw new IOException("Use one cohort name starting with a letter. Avoid dots, spaces and the reserved REF group");
        boolean vep = opts.containsKey("vep");
        if (vep == opts.containsKey("mutations") || vep != opts.containsKey("chain"))
            throw new IOException("Supply --vep with --chain or a prepared --mutations file");
        Path maf = work.resolve(name + ".maf");
        if (vep) {
            report.put("preparation", stats(IntogenHotmapsInputs.run(IntogenCli.file(opts, "vep"),
                    IntogenCli.file(opts, "chain"), maf, warnings)));
        } else {
            Files.copy(IntogenCli.file(opts, "mutations"), maf);
        }
        int missense = checkMaf(maf);
        manifest.put("maf_sha256", FollowupSupport.hash(maf));
        if (prepare) {
            Files.move(maf, products.resolve("cohort.in.maf"));
            return report;
        }
        if (missense == 0) throw new IOException("No missense variants. Check the first VEP consequence");
        long seed = Long.parseLong(FollowupSupport.required(opts, "seed"));
        if (seed < 0 || seed > 0xffffffffL) throw new IOException("Use a NumPy seed in [0,4294967295]");
        Path python = IntogenCli.file(opts, "python");
        Path spectrum = IntogenCli.file(opts, "signature");
        signature(spectrum);
        Path data = directory(opts, "datasets"), hg19 = directory(opts, "hg19");
        var before = hashes(data);
        Path db = data.resolve(REQUIRED.get(0));
        for (String suffix : List.of("-wal", "-journal")) {
            if (Files.exists(Path.of(db + suffix)))
                throw new IOException("Use an offline checkpointed MuPIT database without a pending SQLite journal");
        }
        Path local = work.resolve("mapping.db");
        Files.copy(db, local);
        if (!before.get(REQUIRED.get(0)).equals(FollowupSupport.hash(local)))
            throw new IOException("MuPIT changed during copy");
        unpack(work);
        manifest.put("reference_sha256", before);
        manifest.put("python_sha256", FollowupSupport.hash(python));
        manifest.put("source_archive_sha256", SOURCE);
        manifest.put("launcher_sha256", FollowupSupport.hash(work.resolve("hotmaps_driver.py")));
        original.invoke(List.of(python.toString(), "-E", "-s", "-B", "hotmaps_driver.py", name, data.toString(),
                hg19.toString(), spectrum.toString(), Long.toString(seed)), "hotmaps");
        if (!before.equals(hashes(data))) throw new IOException("A HotMAPS reference changed during analysis");
        var runtime = JsonParser.parseString(Files.readString(work.resolve("runtime.json"))).getAsJsonObject();
        if (runtime.get("seed").getAsLong() != seed || runtime.get("simulations").getAsInt() != 10000
                || runtime.get("structures").getAsInt() < 1)
            throw new IOException("Incomplete HotMAPS simulation. Check runtime.json and the logs");
        Path corrected = work.resolve("corrected.tsv");
        Path independent = products.resolve("native-corrected.tsv");
        String mupit = name + ".maf.mupit";
        report.put("correction", stats(IntogenHotmapsCorrection.run(work.resolve("hotspots.tsv"),
                work.resolve(mupit), independent, warnings)));
        report.put("results", stats(IntogenHotmapsResults.check(work.resolve(name + ".out.gz"),
                work.resolve(name + ".clusters.gz"), corrected, independent, name, warnings)));
        for (String file : List.of("hotspots.tsv", mupit, "coverage_info.txt", "corrected.tsv", "cutoffs.tsv",
                "regions.tsv", "runtime.json", name + ".out.gz", name + ".clusters.gz"))
            Files.move(work.resolve(file), products.resolve(file));
        warnings.add("The upstream hypermutator filter is disabled. Confirm cohort filtering before interpreting results. "
                + "The formatter omits Strand, which pandas 0.24.2 exports as nan. Check hotmaps.stderr and coverage_info.txt.");
        warnings.add("The serial launcher seeds NumPy directly. The original command's seed option alone has no effect. "
                + "Keep the input order, interpreter, references and seed together.");
        return report;
    }
}
