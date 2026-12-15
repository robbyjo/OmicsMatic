/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.StringTokenizer;

/** Runs the unmodified calling stage of Sanger zCall v0.4.5 with precomputed thresholds. */
final class ZcallOriginal {
    static final String HELP = """
            zcall original --bpm manifest.csv --egt model.egt --thresholds thresholds.txt --samples samples.json
              --zcall-dir DIR --plinktools-dir DIR --python PYTHON2 --out NEW [--timeout-seconds N]
            Supply Sanger v0.4.5's directory containing runZCall.py and the directory containing plink.py.
            The samples JSON uses unique uri values and GTC result paths relative to the sample list or absolute.
            Outputs are PLINK PED/MAP/FAM and the original log. Missing inputs or runtimes cause SKIP3.
            """;
    private static final Set<String> OPTIONS = Set.of("bpm", "egt", "thresholds", "samples",
            "zcall-dir", "plinktools-dir", "python", "out", "timeout-seconds");
    private static final Map<String,String> MODULES = Map.of(
            "runZCall.py", "32fa7c3c48b72a58cfe3204fcc45f5a6d0198aad7669427b5659b39b5260dcdc",
            "utilities.py", "d75fcc4302b5d1c0ac39f58b5d57671e79ddfde95a0f86fa0796a36a51816773",
            "calibration.py", "cd48fd75c7e47c3e6e00bd5ec1c9710c93bbc718c13df0b81d8ae8b32f6f9771",
            "plinkWriter.py", "dd5739eeb1181bca441e4e665274b3d87ac388205d77b53b8eddf30f93d8dfce",
            "GTC.py", "bff7332e2d52e9fd92bcddb40a429684648ed3029d6886a684dd77ea050d1278",
            "EGT.py", "1e9511d5234bf70c22db56343da798da7b675ca1606744b246039ee8fd4fda2d",
            "BPM.py", "c5b481644dde81061e3e89e0eefc76c0f13f5a93fcc02b67ad983d4bc871b43e",
            "shared.py", "2d46fa3c406cea1149280e32969863d2ff16128515dae0a4d809e8ce3d6f7c80");
    private static final String PLINKTOOLS = "9c79982997361412975c3330122ab04fea9206fca77d8dfc223b33c0be98b961";
    private static final String SET_PATH = """
            import os, sys
            if sys.version_info[:2] != (2, 7):
                sys.exit('Python 2.7 is required by Sanger zCall v0.4.5')
            sys.path[:0] = [sys.argv[1], sys.argv[2]]
            """;
    private static final String CALL = SET_PATH + """
            import json, runpy, struct
            from BPM import BPM
            from EGT import EGT
            from utilities import ThresholdContainer
            directory, modules, bpm_path, egt_path, thresholds, samples, work, config = sys.argv[1:]
            bpm = BPM(bpm_path)
            egt = EGT(egt_path)
            limits = ThresholdContainer(thresholds)
            names = [line.rstrip().split('\\t')[0] for line in open(thresholds) if 'Tx' not in line]
            if not names or bpm.names != egt.names or bpm.names != names or len(limits.x) != len(names):
                raise ValueError('BPM, EGT and thresholds must contain identical marker names in identical order')
            for sample in json.load(open(samples)):
                with open(sample['result'], 'rb') as gtc:
                    if gtc.read(3) != 'gtc':
                        raise ValueError('Invalid GTC identifier')
                    gtc.read(1)
                    n = struct.unpack('<I', gtc.read(4))[0]
                    entries = dict(struct.unpack('<HI', gtc.read(6)) for i in range(n))
                    if 1000 not in entries:
                        raise ValueError('Missing GTC raw X block')
                    gtc.seek(entries[1000])
                    if struct.unpack('<I', gtc.read(4))[0] != len(names):
                        raise ValueError('GTC marker count differs from BPM, EGT or thresholds')
            entry = os.path.join(directory, 'runZCall.py')
            sys.argv = [entry, '--bpm', bpm_path, '--egt', egt_path, '--thresholds', thresholds,
                        '--samples', samples, '--out', work, '--config', config, '--no-profile',
                        '--plink', 'zcall', '--log', os.path.join(work, 'zcall_log.json')]
            runpy.run_path(entry, run_name='__main__')
            """;

    private ZcallOriginal() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || List.of(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            Map<String,String> opts = FollowupSupport.options(args, OPTIONS);
            return VariantScoreAnalysis.execute("zcall", "original", opts, out, err,
                    (dir, manifest, warnings) -> execute(opts, dir, manifest));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See zcall original --help.");
            return 2;
        }
    }

    private static void execute(Map<String,String> opts, Path dir, Map<String,Object> manifest) throws Exception {
        Path bpm = file(opts, "bpm"), egt = file(opts, "egt");
        Path thresholds = file(opts, "thresholds"), list = file(opts, "samples");
        var inputHashes = new LinkedHashMap<String,String>();
        for (var pair : Map.of("bpm", bpm, "egt", egt, "thresholds", thresholds, "samples", list).entrySet()) {
            inputHashes.put(pair.getKey(), FollowupSupport.hash(pair.getValue()));
        }
        manifest.put("input_sha256", inputHashes);
        Path samples = dir.resolve("samples.json");
        List<String> ids = normalizeSamples(list, samples, inputHashes);
        Path source = requiredPath(opts, "zcall-dir"), plink = requiredPath(opts, "plinktools-dir");
        for (var module : MODULES.entrySet()) requireDigest(source.resolve(module.getKey()), module.getValue());
        requireDigest(plink.resolve("plink.py"), PLINKTOOLS);
        Path config = existing(source.resolve("../etc/config.ini").normalize());
        String python = FollowupSupport.executable(opts.getOrDefault("python", "python2"));
        int timeout = FollowupSupport.integer(opts, "timeout-seconds", 3600, 1, Integer.MAX_VALUE);
        try {
            FollowupSupport.process(List.of(python, "-B", "-s", "-E", "-c", SET_PATH + "\nimport runZCall",
                    source.toString(), plink.toString()), dir, Math.min(timeout, 30));
        } catch (IOException e) {
            throw new NoSuchFileException("Restore Python 2.7, Sanger v0.4.5 and plinktools on this host: " + e.getMessage());
        }
        manifest.put("runtime", "wtsi-npg/zCall v0.4.5, 3bba1bb640bf2505b1187f3d19a569414f02f3ec");
        manifest.put("runtime_module_sha256", MODULES);
        manifest.put("plinktools_sha256", PLINKTOOLS);
        manifest.put("config_sha256", FollowupSupport.hash(config));
        FollowupSupport.process(List.of(python, "-B", "-s", "-E", "-c", CALL, source.toString(), plink.toString(),
                bpm.toString(), egt.toString(), thresholds.toString(), samples.toAbsolutePath().toString(),
                dir.toAbsolutePath().toString(), config.toString()), dir, timeout);
        verifyOutput(dir, ids, manifest);
    }

    private static Path requiredPath(Map<String,String> opts, String key) throws IOException {
        String value = opts.get(key);
        if (value == null || value.isBlank()) throw new NoSuchFileException("Supply --" + key);
        return Path.of(value).toAbsolutePath().normalize();
    }

    private static Path existing(Path path) throws IOException {
        if (!Files.isRegularFile(path)) throw new NoSuchFileException(path.toString());
        return path;
    }

    private static Path file(Map<String,String> opts, String name) throws IOException {
        return existing(requiredPath(opts, name));
    }

    private static void requireDigest(Path input, String expected) throws IOException {
        if (!expected.equals(FollowupSupport.hash(existing(input)))) {
            throw new NoSuchFileException("Restore the pinned upstream release member " + input);
        }
    }

    private static List<String> normalizeSamples(Path list, Path target, Map<String,String> hashes) throws IOException {
        Object parsed = SimpleJson.parse(Files.readString(list));
        if (!(parsed instanceof List<?> records) || records.isEmpty()) throw new IOException("Expected a nonempty samples JSON array");
        var normalized = new ArrayList<Map<String,Object>>();
        var ids = new ArrayList<String>();
        var seen = new HashSet<String>();
        for (Object record : records) {
            if (!(record instanceof Map<?,?> row) || !(row.get("uri") instanceof String id) || id.isBlank()
                    || id.chars().anyMatch(Character::isWhitespace) || !seen.add(id)
                    || !(row.get("result") instanceof String value) || value.isBlank()) {
                throw new IOException("Expected a unique, whitespace-free uri and a GTC result path for each sample");
            }
            Path gtc = existing(list.getParent().resolve(value).normalize());
            hashes.put("gtc:" + id, FollowupSupport.hash(gtc));
            var sample = new LinkedHashMap<String,Object>();
            sample.put("uri", id);
            sample.put("result", gtc.toString());
            if (row.containsKey("gender_code")) {
                String sex = String.valueOf(row.get("gender_code"));
                if (!sex.matches("-?[0-9]+")) throw new IOException("gender_code must be an integer for " + id);
                sample.put("gender_code", sex);
            }
            ids.add(id);
            normalized.add(sample);
        }
        Files.writeString(target, NextflowJson.json(normalized) + "\n");
        return ids;
    }

    static void verifyOutput(Path dir, List<String> ids, Map<String,Object> manifest) throws IOException {
        for (String name : List.of("zcall.ped", "zcall.map", "zcall.fam", "zcall_log.json")) {
            if (!Files.isRegularFile(dir.resolve(name))) throw new IOException("Incomplete Sanger output: " + name);
        }
        Object parsed = SimpleJson.parse(Files.readString(dir.resolve("zcall_log.json")));
        if (!(parsed instanceof Map<?,?> log)) throw new IOException("Missing Sanger JSON result");
        long markers = count(log, "total_snps");
        long calls = count(log, "total_calls"), attempts = count(log, "zcall_attempts"), gains = count(log, "zcall_gains");
        if (markers <= 0 || count(log, "total_samples") != ids.size() || calls != Math.multiplyExact(markers, (long)ids.size())
                || gains > attempts || attempts > calls) throw new IOException("Inconsistent Sanger genotype counts");
        try (var map = Files.newBufferedReader(dir.resolve("zcall.map"))) {
            long observed = 0;
            for (String row; (row = map.readLine()) != null; observed++) {
                if (new StringTokenizer(row).countTokens() != 4) throw new IOException("Malformed Sanger MAP row");
            }
            if (observed != markers) throw new IOException("Unexpected Sanger MAP dimensions");
        }
        try (var ped = Files.newBufferedReader(dir.resolve("zcall.ped")); var fam = Files.newBufferedReader(dir.resolve("zcall.fam"))) {
            for (String id : ids) {
                String line = ped.readLine(), family = fam.readLine();
                if (line == null || family == null) throw new IOException("Incomplete Sanger PED/FAM output");
                var genotypes = new StringTokenizer(line);
                var fields = new StringTokenizer(family);
                if (fields.countTokens() != 6 || genotypes.countTokens() != 6 + 2 * markers)
                    throw new IOException("Unexpected Sanger PED/FAM dimensions for " + id);
                for (int field = 0; field < 6; field++) {
                    String value = fields.nextToken();
                    if (!value.equals(genotypes.nextToken()) || (field < 2 && !value.equals(id)))
                        throw new IOException("Sanger PED/FAM sample identity differs for " + id);
                }
            }
            if (ped.readLine() != null || fam.readLine() != null) throw new IOException("Unexpected extra Sanger samples");
        }
        var outputs = new LinkedHashMap<String,String>();
        for (String name : List.of("zcall.ped", "zcall.map", "zcall.fam", "zcall_log.json")) {
            outputs.put(name, FollowupSupport.hash(dir.resolve(name)));
        }
        manifest.put("output_sha256", outputs);
        manifest.put("total_calls", calls);
        manifest.put("zcall_attempts", attempts);
        manifest.put("zcall_gains", gains);
    }

    private static long count(Map<?,?> log, String field) throws IOException {
        Object value = log.get(field);
        if (!(value instanceof Number number) || !number.toString().matches("[0-9]+"))
            throw new IOException("Invalid Sanger count " + field);
        return number.longValue();
    }
}
