/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.genetics.PlinkBedDataset;
import org.jlinalg.genetics.PlinkFisher;
import org.jlinalg.cli.AnalysisFileSupport.Pin;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** PLINK 1.9 case/control differential missingness, with optional QC exclusion rules. */
final class PlinkTestMissing {
    private PlinkTestMissing() {}
    static final String HELP = """
            plink-tools --task test-missing --bfile PREFIX --out NEW
              [--binary-coding 1/2|0/1] [--allow-no-sex true|false] [--midp true|false]
              [--pfilter P] [--min-missingness-p P] [--bonferroni-tests N]
              [--max-missingness-gap FRACTION] [--write-bed true|false]
              Native two-sided Fisher test of missing genotype calls in cases vs controls.
              Read FAM phenotypes (default control 1, case 2). Boolean options default to false.
              --pfilter limits plink.missing to raw P <= cutoff. No QC cutoff is applied by default.
              --min-missingness-p flags P < cutoff, after Bonferroni if N is supplied.
              --max-missingness-gap flags a strictly larger absolute difference in missing rates.
              Filtered panels retain all samples and untested variants. Apply other QC separately.
              SKIP3 missing panel or group. FAIL2 malformed input. See docs/literature/plink-missing.md.
            """;
    static final Set<String> ALLOWED = Set.of("task","bfile","out","options-file","binary-coding",
            "allow-no-sex","midp","pfilter","min-missingness-p","bonferroni-tests","max-missingness-gap","write-bed");

    private static double probability(Map<String,String> opts, String name, double fallback) throws IOException {
        if (!opts.containsKey(name)) return fallback;
        double p = PhmTables.number(opts.get(name),name);
        if (!(p > 0 && p <= 1)) throw new IOException("Use 0 < --" + name + " <= 1");
        return p;
    }

    private record Settings(boolean mid, boolean write, double report, double cutoff, int tests, BigDecimal gap) {
        static Settings parse(Map<String,String> options) throws IOException {
            boolean mid = PhmTables.flag(options,"midp",false);
            boolean write = PhmTables.flag(options,"write-bed",false);
            double report = probability(options,"pfilter",1);
            double cutoff = probability(options,"min-missingness-p",0);
            int tests = PhmTables.positive(options.getOrDefault("bonferroni-tests","1"),"bonferroni-tests");
            BigDecimal gap = null;
            if (options.containsKey("max-missingness-gap")) {
                gap = new BigDecimal(options.get("max-missingness-gap"));
                if (gap.signum() < 0 || gap.compareTo(BigDecimal.ONE) > 0)
                    throw new IOException("Use 0 <= --max-missingness-gap <= 1");
            }
            if (write && cutoff == 0 && gap == null)
                throw new IOException("Supply --min-missingness-p or --max-missingness-gap before writing filtered genotypes");
            return new Settings(mid,write,report,cutoff,tests,gap);
        }
    }

    static int run(PlinkToolsCli.Parsed parsed, PrintStream out, PrintStream err) {
        var opts = parsed.options();
        return VariantScoreAnalysis.execute("plink-tools","test-missing",opts,out,err,(dir,m,w) -> {
            PlinkToolsCli.validateOptions(opts,ALLOWED);
            if (parsed.recipeSha256() != null) m.put("recipe_sha256",parsed.recipeSha256());
            String coding = opts.getOrDefault("binary-coding","1/2");
            if (!coding.equals("1/2") && !coding.equals("0/1"))
                throw new IOException("Use --binary-coding 1/2 or 0/1");
            boolean allow = PhmTables.flag(opts,"allow-no-sex",false);
            Settings config = Settings.parse(opts);
            Path prefix = Path.of(FollowupSupport.required(opts,"bfile")).toAbsolutePath().normalize();
            var pins = new LinkedHashMap<String,Pin>();
            for (String ext : List.of("bed","bim","fam")) pins.put(ext,Pin.read(Path.of(prefix+"."+ext)));
            try (var bed = PlinkBedDataset.open(prefix,Set.of())) {
                Path fam = pins.get("fam").path();
                var samples = PlinkMissingCalls.read(bed.samples(),fam,dir,coding.equals("0/1"),allow,w);
                scan(bed,samples,pins.get("bim").path(),dir,config,m,w);
                if (config.write) Files.copy(fam,dir.resolve("filtered.fam"));
            }
            var hashes = new LinkedHashMap<String,String>();
            for (var entry : pins.entrySet()) {
                Pin p = entry.getValue();
                p.check();
                if (!FollowupSupport.hash(p.path()).equals(p.sha256()))
                    throw new IOException("Genotype panel changed during analysis. Supply a stable copy");
                p.check();
                hashes.put(entry.getKey(),p.sha256());
            }
            m.put("input_sha256",hashes);
            m.put("binary_coding",coding);
            m.put("allow_no_sex",allow);
            m.put("midp",config.mid);
            m.put("pfilter",config.report);
            if (config.cutoff > 0) m.put("min_missingness_p",config.cutoff);
            if (config.gap != null) m.put("max_missingness_gap",config.gap.toString());
            m.put("bonferroni_tests",config.tests);
            m.put("filtered_panel",config.write);
        });
    }

    private static int chromosome(String raw) throws IOException {
        String name = raw.toUpperCase(Locale.ROOT);
        if (name.startsWith("CHR")) name = name.substring(3);
        return switch (name) {
            case "X" -> 23;
            case "Y" -> 24;
            case "XY" -> 25;
            case "MT","M" -> 26;
            default -> {
                if (!name.matches("[0-9]{1,2}") || Integer.parseInt(name) > 26)
                    throw new IOException("Unknown human chromosome " + raw + ". Use 0-22, X, Y, XY or MT");
                yield Integer.parseInt(name);
            }
        };
    }

    private static String rate(long missing, long total) {
        return total == 0 ? "NA" : Double.toString((double)missing / total);
    }

    private static void scan(PlinkBedDataset bed, PlinkMissingCalls panel, Path bim, Path dir,
                             Settings options, Map<String,Object> manifest, List<String> warnings) throws IOException {
        long rows = 0, tested = 0, printed = 0, excluded = 0, allMissing = 0, noGroup = 0, tiny = 0;
        boolean sexChrom = false;
        try (var meta = Files.newBufferedReader(bim);
             var table = output(dir,"variants.tsv","BIM_ROW","CHR","SNP","BP","CASE_MISSING","CASE_TOTAL",
                     "CONTROL_MISSING","CONTROL_TOTAL","F_MISS_A","F_MISS_U","P","LOG_P","STATUS","EXCLUDE",
                     "ADJUSTED_P","ABS_GAP","FAIL_P","FAIL_GAP");
             var plink = output(dir,"plink.missing","CHR","SNP","F_MISS_A","F_MISS_U","P");
             var kept = options.write ? Files.newBufferedWriter(dir.resolve("filtered.bim")) : null;
             var packed = options.write ? new BufferedOutputStream(Files.newOutputStream(dir.resolve("filtered.bed"))) : null) {
            if (options.write) packed.write(new byte[]{0x6c,0x1b,1});
            String line;
            while ((line = meta.readLine()) != null) {
                if (line.isBlank()) continue;
                String[] f = line.strip().split("[ \\t]+");
                int chr = chromosome(f[0]);
                if (chr == 23 || chr == 24) sexChrom = true;
                if (Long.parseLong(f[3]) < 0) throw new IOException("Negative BIM position for " + f[1]);
                byte[] row = bed.readPackedRow(rows++);
                var x = panel.count(row,chr);
                String status = x.status();
                String rateA = rate(x.a(),x.nCase()), rateU = rate(x.b(),x.nControl());
                long denominator = (long)x.nCase() * x.nControl();
                long numerator = Math.abs((long)x.a() * x.nControl() - (long)x.b() * x.nCase());
                String gap = rate(numerator,denominator);
                String p = "NA", log = "NA", adjusted = "NA";
                boolean failP = false, failGap = false;
                if (status.equals("OK")) {
                    tested++;
                    var result = PlinkFisher.test(x.a(),x.b(),x.nCase()-x.a(),x.nControl()-x.b(),options.mid);
                    double value = result.p();
                    if (!(value >= 0 && value <= 1) || !Double.isFinite(result.logP()))
                        throw new IOException("Invalid exact probability at BIM row " + rows);
                    if (value == 0) {
                        status = "UNDERFLOW";
                        tiny++;
                    }
                    p = Double.toString(value);
                    log = Double.toString(result.logP());
                    double corrected = Math.min(1,value * options.tests);
                    adjusted = Double.toString(corrected);
                    // Use the log tail if a correction could restore an underflowed probability.
                    if (value < Double.MIN_NORMAL && options.tests > 1) {
                        double logAdjusted = result.logP() + Math.log(options.tests);
                        adjusted = Double.toString(Math.exp(logAdjusted));
                        failP = options.cutoff > 0 && logAdjusted < Math.log(options.cutoff);
                    } else failP = corrected < options.cutoff;
                    // Comparing integer products preserves equality at decimal boundaries such as .02.
                    failGap = options.gap != null && BigDecimal.valueOf(numerator)
                            .compareTo(options.gap.multiply(BigDecimal.valueOf(denominator))) > 0;
                    if (value <= options.report) {
                        printed++;
                        plink.printRecord(chr,f[1],rateA,rateU,p);
                    }
                } else if (status.equals("ALL_MISSING")) allMissing++;
                else if (status.equals("NO_GROUP")) noGroup++;
                boolean exclude = failP || failGap;
                table.printRecord(rows,chr,f[1],f[3],x.a(),x.nCase(),x.b(),x.nControl(),rateA,rateU,
                        p,log,status,exclude,adjusted,gap,failP,failGap);
                if (exclude) excluded++;
                else if (options.write) {
                    kept.write(line);
                    kept.write('\n');
                    packed.write(row);
                }
            }
        }
        if (rows != bed.variantCount()) throw new IOException("BIM row count changed during analysis");
        if (options.write && excluded == rows)
            throw new IOException("All variants excluded. Inspect the report first with --write-bed false");
        if (options.tests > 1 && options.tests < tested)
            warnings.add("WARNING. The supplied Bonferroni count is smaller than the tested panel. Verify the testing family.");
        if (sexChrom) warnings.add("WARNING. Check sex coding and split pseudoautosomal regions to XY before interpreting X or Y results.");
        if (allMissing + noGroup > 0)
            warnings.add("WARNING. Untested variants include " + allMissing + " all-missing and " + noGroup
                    + " without both groups. These are retained. Apply call-rate and sample QC separately.");
        if (tiny > 0) warnings.add("WARNING. " + tiny + " raw P values underflowed. Use natural LOG_P in variants.tsv.");
        if (tested == 0) warnings.add("WARNING. No variant could be tested. Review STATUS in variants.tsv and the FAM phenotypes.");
        else if (printed == 0) warnings.add("WARNING. No raw P passed --pfilter. Review all tests in variants.tsv.");
        manifest.put("variants",rows);
        manifest.put("tested",tested);
        manifest.put("reported",printed);
        manifest.put("excluded",excluded);
        manifest.put("all_missing",allMissing);
        manifest.put("no_group",noGroup);
        manifest.put("no_missing",rows-tested-allMissing-noGroup);
        manifest.put("underflow",tiny);
    }
}
