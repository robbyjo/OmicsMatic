/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;
import static org.jlinalg.cli.FollowupSupport.*;

/** Verify the actual PLINK sample and marker sets before summing autosomes. */
final class PlinkScoreParts {
    private PlinkScoreParts() {}
    private static final String HEADER = "CHR\tMODEL\tMISSING\tABSENT\tAMBIGUOUS\tMHC\tVARIANTS\tREPORT_SHA256\tVARS_SHA256\tWEIGHTS_SHA256";
    private static final Set<String> PALINDROMES = Set.of("AT", "TA", "GC", "CG");

    @FunctionalInterface interface Pin { Path read(String key, Path file) throws IOException; }

    record Spec(int chr, String model, String missing, String absent, String ambiguous, int start, int end) {
        static Spec parse(Map<String,String> o) throws IOException {
            String model = required(o,"model-id"), missing = required(o,"missing"), absent = required(o,"absent");
            String ambiguous = required(o,"ambiguous"), region = required(o,"mhc");
            int chr = chromosome(required(o,"chromosome"));
            if (!model.matches("[a-zA-Z0-9][a-zA-Z0-9._-]{0,127}"))
                throw new IOException("Use a short alphanumeric --model-id with optional dots, underscores and hyphens");
            if (!Set.of("mean","omit").contains(missing) || !Set.of("fail","skip").contains(absent)
                    || !Set.of("keep","drop").contains(ambiguous))
                throw new IOException("Choose --missing mean|omit, --absent fail|skip and --ambiguous keep|drop");
            int from = 0, to = 0;
            if (!region.equals("none")) {
                if (!region.matches("[1-9][0-9]{0,8}-[1-9][0-9]{0,8}"))
                    throw new IOException("Specify --mhc none or inclusive chromosome 6 START-END in the panel build");
                String[] ends = region.split("-");
                from = Integer.parseInt(ends[0]);
                to = Integer.parseInt(ends[1]);
                if (from > to) throw new IOException("Reversed MHC bounds");
            }
            return new Spec(chr,model,missing,absent,ambiguous,from,to);
        }

        String exclude(int position, String a1, String a2) {
            if (chr == 6 && start != 0 && position >= start && position <= end) return "MHC";
            return ambiguous.equals("drop") && PALINDROMES.contains(a1+a2) ? "AMBIGUOUS" : null;
        }

        String policy() {
            return String.join("\t",model,missing,absent,ambiguous,start == 0 ? "none" : start+"-"+end);
        }
    }

    private static int chromosome(String value) throws IOException {
        if (!value.matches("[1-9]|1[0-9]|2[0-2]")) throw new IOException("Expected chromosome 1 through 22");
        return Integer.parseInt(value);
    }

    private static void samples(Path psam, Path report) throws IOException {
        try (var in = Files.newBufferedReader(psam); var scored = Files.newBufferedReader(report)) {
            String line;
            do { line = in.readLine(); } while (line != null && line.startsWith("##"));
            if (line == null || !line.startsWith("#")) throw new IOException("Require a PSAM header");
            var h = Arrays.asList(line.substring(1).split("[ \t]+"));
            int iid = h.indexOf("IID"), fid = h.indexOf("FID"), sid = h.indexOf("SID");
            if (iid < 0 || new HashSet<>(h).size() != h.size()) throw new IOException("Check PSAM IID and header");
            scored.readLine();
            while ((line = in.readLine()) != null) {
                String[] fields = line.strip().split("[ \t]+");
                if (fields.length != h.size() || sid >= 0 && !fields[sid].equals("0"))
                    throw new IOException("Require complete PSAM rows with one sample per FID and IID and no nonzero SID");
                String row = scored.readLine();
                String key = (fid < 0 ? "0" : fields[fid]) + "\t" + fields[iid] + "\t";
                if (row == null || !row.startsWith(key)) throw new IOException("PLINK score sample order differs from PSAM");
            }
            if (scored.readLine() != null) throw new IOException("Extra PLINK score samples");
        }
    }

    private static void markers(Path weights, Path variants, int count, Set<String> all) throws IOException {
        var ids = new HashSet<String>();
        try (var in = Files.newBufferedReader(weights)) {
            if (!"ID\tA1\tBETA".equals(in.readLine())) throw new IOException("Check prepared weights header");
            for (String s; (s = in.readLine()) != null;) {
                String[] f = s.split("\t",-1);
                if (f.length != 3 || f[0].isBlank() || !ids.add(f[0]) || all != null && !all.add(f[0]))
                    throw new IOException("Invalid or repeated scored ID within or across chromosomes");
            }
        }
        if (ids.size() != count) throw new IOException("Prepared variant count differs from receipt");
        try (var in = Files.newBufferedReader(variants)) {
            for (String id; (id = in.readLine()) != null;)
                if (!ids.remove(id)) throw new IOException("Unexpected or repeated variant in PLINK .sscore.vars");
        }
        if (!ids.isEmpty()) throw new IOException("PLINK omitted prepared variants. Verify IDs and effect alleles");
    }

    static void finish(Spec spec, int count, Path psam, Path dir,
                       Map<String,Object> manifest, List<String> warnings) throws IOException {
        Path report = dir.resolve("result.sscore"), ids = dir.resolve("result.sscore.vars"), w = dir.resolve("weights.tsv");
        samples(psam,report);
        markers(w,ids,count,null);
        PlinkScoreTotals.combine(Map.of(spec.chr(),report),Map.of(spec.chr(),count),spec.missing(),
                "none",dir,manifest,warnings);
        String data = spec.chr() + "\t" + spec.policy() + "\t" + count + "\t"
                + hash(report) + "\t" + hash(ids) + "\t" + hash(w);
        Files.writeString(dir.resolve("score-part.tsv"),HEADER + "\n" + data + "\n");
        manifest.put("score_part_sha256",hash(dir.resolve("score-part.tsv")));
    }

    private static Map<Integer,Path> plan(Path parts, String scope) throws IOException {
        Map<Integer,Path> dirs = new TreeMap<>();
        try (var in = Files.newBufferedReader(parts)) {
            if (!"CHR\tDIRECTORY".equals(in.readLine())) throw new IOException("Expected CHR and DIRECTORY separated by a tab");
            for (String line; (line = in.readLine()) != null;) {
                String[] f = line.split("\t",-1);
                if (f.length != 2 || f[1].isBlank()) throw new IOException("Supply a result directory per chromosome");
                if (dirs.putIfAbsent(chromosome(f[0]),parts.toAbsolutePath().resolveSibling(f[1]).normalize()) != null)
                    throw new IOException("Duplicate chromosome in parts table");
            }
        }
        if (scope.equals("autosomes") && dirs.size() != 22)
            throw new IOException("All 22 chromosomes are required for --scope autosomes");
        if (scope.equals("subset") && (dirs.isEmpty() || dirs.size() == 22))
            throw new IOException("Supply 1 to 21 chromosomes for --scope subset");
        if (!Set.of("autosomes","subset").contains(scope)) throw new IOException("Choose --scope autosomes or subset");
        return dirs;
    }

    static void combine(Path parts, Path pcs, String scope, String standardize, Path dir,
                        Map<String,Object> manifest, List<String> warnings, Pin pin) throws IOException {
        var dirs = plan(parts,scope);
        Map<Integer,Path> reports = new TreeMap<>();
        Map<Integer,Integer> counts = new TreeMap<>();
        Set<String> scored = new HashSet<>();
        if (scope.equals("subset")) warnings.add("WARNING. Partial chromosome sum. Use all 22 autosomes for genome-wide scoring.");
        if (pcs != null && !Set.of("sample","population").contains(standardize))
            throw new IOException("With --pcs choose --standardize sample or population");
        Spec first = null;
        var engines = new TreeMap<String,String>();
        try (var ledger = Files.newBufferedWriter(dir.resolve("chromosomes.tsv"))) {
            ledger.write(HEADER + "\n");
            for (var item : dirs.entrySet()) {
                int chr = item.getKey();
                Path d = item.getValue();
                String prefix = "chr" + chr + "_";
                Path status = pin.read(prefix+"status",d.resolve("analysis-status.json"));
                Path receipt = pin.read(prefix+"part",d.resolve("score-part.tsv"));
                Path source = pin.read(prefix+"manifest",d.resolve("manifest.yaml"));
                engines.put("chr"+chr,verifyStatus(source,status,receipt,chr,warnings));
                var lines = Files.readAllLines(receipt);
                if (lines.size() != 2 || !HEADER.equals(lines.get(0))) throw new IOException("Invalid score-part.tsv");
                String[] f = lines.get(1).split("\t",-1);
                if (f.length != 10 || chromosome(f[0]) != chr || !f[6].matches("[1-9][0-9]{0,8}"))
                    throw new IOException("Check chromosome assignment and marker count for chromosome " + chr);
                var spec = Spec.parse(Map.of("chromosome",f[0],"model-id",f[1],"missing",f[2],
                        "absent",f[3],"ambiguous",f[4],"mhc",f[5]));
                if (first == null) first = spec;
                if (!first.policy().equals(spec.policy()))
                    throw new IOException("Use one model ID, missing policy, ambiguity, absence and MHC selection across chromosomes");
                int count = Integer.parseInt(f[6]);
                Path report = pin.read(prefix+"report",d.resolve("result.sscore"));
                Path ids = pin.read(prefix+"ids",d.resolve("result.sscore.vars"));
                Path w = pin.read(prefix+"weights",d.resolve("weights.tsv"));
                if (!hash(report).equals(f[7]) || !hash(ids).equals(f[8]) || !hash(w).equals(f[9]))
                    throw new IOException("Changed score files on chromosome " + chr + ". Restore the complete original directory");
                markers(w,ids,count,scored);
                reports.put(chr,report);
                counts.put(chr,count);
                ledger.write(lines.get(1) + "\n");
            }
        }
        manifest.put("score_engines",engines);
        if (new HashSet<>(engines.values()).size() > 1)
            warnings.add("WARNING. Mixed Java and PLINK 2 score reports. PLINK rounds chromosome sums. "
                    + "Use one engine for all chromosomes when precision affects comparisons.");
        manifest.put("score_model_id",first.model());
        manifest.put("score_scope",scope);
        manifest.put("score_chromosomes",List.copyOf(dirs.keySet()));
        PlinkScoreTotals.combine(reports,counts,first.missing(),pcs == null ? standardize : "none",dir,manifest,warnings);
        if (pcs != null) PlinkScoreAdjustment.adjust(pcs,dir,standardize,manifest);
    }

    private static boolean knownEngine(Map<?,?> manifest) {
        if (manifest.containsKey("score_engine"))
            return PlinkNativeScore.ENGINE.equals(manifest.get("score_engine"))
                    && "java".equals(manifest.get("engine")) && !manifest.containsKey("upstream_engine");
        return "plink2".equals(manifest.get("upstream_engine")) && !manifest.containsKey("engine");
    }

    private static String verifyStatus(Path source, Path status, Path receipt, int chr, List<String> warnings)
            throws IOException {
        var settings = new org.yaml.snakeyaml.LoaderOptions();
        settings.setAllowDuplicateKeys(false);
        var yaml = new org.yaml.snakeyaml.Yaml(new org.yaml.snakeyaml.constructor.SafeConstructor(settings));
        Object raw;
        try (var in = Files.newBufferedReader(source)) { raw = yaml.load(in); }
        Object state = SimpleJson.parse(Files.readString(status));
        if (!(raw instanceof Map<?,?> m) || !"plink-tools dosage".equals(m.get("operation"))
                || !"score".equals(m.get("dosage_operation")) || !knownEngine(m)
                || !(m.get("output_sha256") instanceof Map<?,?> hashes)
                || !hash(receipt).equals(hashes.get("score-part.tsv")) || !hash(status).equals(hashes.get("analysis-status.json"))
                || !(state instanceof Map<?,?> result) || !"0".equals(String.valueOf(result.get("exit_code")))
                || !List.of("completed","completed-with-warnings").contains(result.get("status"))
                || !result.get("status").equals(m.get("analysis_status")))
            throw new IOException("Require a successful, unchanged score directory for chromosome " + chr);
        if ("completed-with-warnings".equals(result.get("status")))
            warnings.add("WARNING. Check chromosome " + chr + " WARNINGS.md and weight-audit.tsv before interpreting the sum.");
        return m.containsKey("score_engine") ? PlinkNativeScore.ENGINE : "plink2";
    }
}
