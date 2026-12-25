/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.genetics.PredictDb;
import org.jlinalg.cli.PredixcanBgen.Sample;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.FollowupSupport.*;

final class PredixcanCli {
    private PredixcanCli() {}
    private static final String HELP = """
            predixcan --model MODEL.db --dosage GENO.txt.gz --samples FID_IID.tsv --out NEW
            predixcan --model MODEL.db --vcf GENO.vcf.gz --mode gt|ds --out NEW
            predixcan --model MODEL.db --vcf-list FILES.txt --mode gt|ds --out NEW
            predixcan --model MODEL.db --bgen GENO.bgen [--sample FILE.sample] [--use-rsid true] --out NEW
              Predict expression per person from fitted PredictDB weights. All computation is local.
              --schema predictdb|rossi-cis  Select the published allele column names.
              --key varID  Choose a literal model key column. Default uses rsid.
              --match id|b38  VCF only. b38 requires positions already on GRCh38.
              --genes FILE  One exact model gene ID per line. Use smaller sets to limit memory.
              --skip-palindromic true  Drop strand-ambiguous variants before scoring.
              Read WARNINGS.md, variants.tsv and coverage.tsv before using predictions.tsv.
              Missing inputs or no overlap skip with exit 3. Invalid inputs fail with exit 2.
            predixcan estimate-phi --method job --chi-table Z2.tsv --sample-size N --h2 H [--model INPUT.db] --out NEW
            predixcan estimate-phi --method grid (--grid-files SETTINGS.tsv | --grid MEANS.tsv) [--model INPUT.db] --out NEW
              Use null squared statistics only. Each column identifies a gene. See phi.tsv before using model.db.
              The job uses one setting and two SEs. The grid fits a slope plus one SE across settings.
              See docs/literature/predixcan.md for dosage layout, sample order and study limits.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            if (args[0].equals("estimate-phi"))
                return PredixcanPhi.run(Arrays.copyOfRange(args, 1, args.length), out, err);
            var opts = options(args, Set.of("model", "schema", "key", "genes", "dosage", "samples", "vcf",
                    "vcf-list", "mode", "match", "bgen", "sample", "use-rsid", "skip-palindromic", "out"));
            return VariantScoreAnalysis.execute("PrediXcan", "predict", opts, out, err,
                    (dir, meta, warnings) -> predict(opts, dir, meta, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See predixcan --help.");
            return 2;
        }
    }

    private static Set<String> lines(Pin file) throws IOException {
        var unique = new LinkedHashSet<String>();
        try (var in = textReader(file.path())) {
            for (String line; (line = in.readLine()) != null;)
                if (line.isBlank() || !line.equals(line.strip()) || !unique.add(line))
                    throw new IOException("Expected unique, unpadded entries in " + file.path());
        }
        if (unique.isEmpty()) throw new IOException("Empty list " + file.path());
        return unique;
    }

    private static void predict(Map<String,String> opts, Path dir, Map<String,Object> meta, List<String> warnings)
            throws IOException {
        boolean bgen = opts.containsKey("bgen"), text = opts.containsKey("dosage");
        if (List.of("dosage", "vcf", "vcf-list", "bgen").stream().filter(opts::containsKey).count() != 1)
            throw new IOException("Select exactly one of --dosage, --vcf, --vcf-list or --bgen");
        if (text != opts.containsKey("samples")) throw new IOException("Supply --samples only and always for --dosage");
        if (!bgen && (opts.containsKey("sample") || opts.containsKey("use-rsid")))
            throw new IOException("Use --sample or --use-rsid only with --bgen");
        if ((text || bgen) && (opts.containsKey("match") || opts.containsKey("mode")))
            throw new IOException("--match and --mode require VCF input");
        var schema = switch (opts.getOrDefault("schema", "predictdb")) {
            case "predictdb" -> PredictDb.AlleleColumns.PREDICTDB;
            case "rossi-cis" -> PredictDb.AlleleColumns.ROSSI_CIS;
            default -> throw new IOException("Choose --schema predictdb or rossi-cis");
        };
        var files = new LinkedHashMap<String,Pin>();
        for (String key : List.of("model", "genes", "dosage", "samples", "vcf", "vcf-list", "bgen", "sample"))
            if (opts.containsKey(key)) files.put(key, input(opts, key));
        var cohort = new LinkedHashSet<Path>();
        Path sampleFile = files.containsKey("sample") ? files.get("sample").path() : null;
        List<Sample> samples;
        if (text) samples = PredixcanInput.pairs(files.get("samples").path());
        else if (bgen) samples = PredixcanBgen.samples(files.get("bgen").path(), sampleFile);
        else {
            if (files.containsKey("vcf")) cohort.add(files.get("vcf").path());
            else {
                var manifest = files.get("vcf-list");
                for (String item : lines(manifest)) {
                    Path path = manifest.path().resolveSibling(item).normalize();
                    if (!cohort.add(path)) throw new IOException("Repeated VCF file " + path);
                    files.put("vcf_" + cohort.size(), Pin.read(path));
                }
            }
            samples = PredixcanInput.samples(cohort.iterator().next());
        }
        if (samples.isEmpty() || new HashSet<>(samples).size() != samples.size())
            throw new IOException("Expected nonempty, unique FID and IID pairs");

        var model = files.get("model");
        PredictDb.SelectedModel selected;
        try {
            var limits = new PredictDb.Limits(4L << 30, 5_000_000, 500_000, 600);
            selected = PredictDb.readSelected(model.path(), limits, new PredictDb.Key(opts.get("key")), schema, () -> {});
        } catch (PredictDb.Unavailable e) {
            throw new VariantScoreAnalysis.Unavailable(e.getMessage());
        }
        meta.put("effective_key", selected.effectiveColumn());
        meta.put("source_b38_prefix", selected.sourceB38PrefixApplied());
        meta.put("allele_schema", schema.name());
        if (selected.sourceB38PrefixApplied()) warnings.add("MODEL KEY. The original explicit key rule prefixed every ID with chr. Check variants.tsv.");
        var genes = files.containsKey("genes") ? lines(files.get("genes")) : null;
        long capacity = Runtime.getRuntime().maxMemory() / (4L * Double.BYTES);
        var score = new PredixcanScore(selected.model(), genes, bool(opts, "skip-palindromic", false), samples.size(), capacity);
        if (text) PredixcanInput.text(files.get("dosage").path(), samples.size(), score);
        else if (bgen) PredixcanBgen.read(files.get("bgen").path(), sampleFile,
                bool(opts, "use-rsid", false), score.identifiers(), score::accept);
        else {
            boolean ds = switch (required(opts, "mode")) {
                case "gt" -> false;
                case "ds" -> true;
                default -> throw new IOException("Choose --mode gt or ds for VCF");
            };
            boolean b38 = switch (opts.getOrDefault("match", "id")) {
                case "id" -> false;
                case "b38" -> true;
                default -> throw new IOException("Choose --match id or b38");
            };
            if (b38) warnings.add("BUILD. Coordinate matching assumes GRCh38. Verify the input assembly before using the predictions.");
            for (Path vcf : cohort) PredixcanInput.vcf(vcf, ds, b38, samples, score, warnings);
        }
        score.write(dir, samples, meta, warnings);
        PredictDb.requireStandalone(model.path());
        var digests = new LinkedHashMap<String,String>();
        for (var file : files.entrySet()) {
            file.getValue().check();
            digests.put(file.getKey(), file.getValue().sha256());
        }
        meta.put("input_sha256", digests);
    }
}
