/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.math.BigDecimal;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

import static org.jlinalg.cli.FollowupSupport.*;

/** PLINK 1.9 Haploview/Gabriel block calling and independent length analysis. */
final class PlinkBlocksCli {
    private PlinkBlocksCli() {}
    static final String HELP = """
        plink-tools --task blocks --operation call|review --out NEW
          call: --bfile PREFIX --phenotype ignore|require [--home SEALED_HOME]
                [--keep FID_IID] [--extract IDS] [--profile standard|p235] [--hwe P]
                [--blocks-min-maf 0.05] [--blocks-max-kb 200] [--small-span default|unlimited]
                [--blocks-strong-lowci 0.70] [--blocks-strong-highci 0.98]
                [--blocks-recomb-highci 0.90] [--blocks-inform-frac 0.95]
                [--threads 1 --memory-mib 768 --timeout-seconds 3600]
            P235 requires --phenotype ignore and an explicit positive --hwe. Use autosomal SNPs.
          review: --reports PREFIX --bim FILE checks paired .blocks and .blocks.det without PLINK.
          Either: [--region CHR:START-END] [--targets TSV] with TARGET and LENGTH_BP.
          Inclusive bp. All ranks are descriptive over supplied blocks only.
          Check WARNINGS.md and analysis-status.json. Restore missing inputs or runtime on exit 3.
          Correct invalid inputs or settings on exit 2. Use a new directory. See docs/literature/plink-blocks.md.
        """;
    private static final Set<String> COMMON = Set.of("task","operation","options-file","out","targets","region");
    private static final Set<String> REVIEW = Set.of("reports","bim");
    private static final List<String> NUMERIC = List.of("blocks-max-kb","blocks-min-maf","blocks-strong-lowci",
            "blocks-strong-highci","blocks-recomb-highci","blocks-inform-frac");
    private static final Set<String> CALL = Set.of("bfile","keep","extract","profile","phenotype","home",
            "small-span","hwe","threads","memory-mib","timeout-seconds");
    static final Set<String> ALLOWED = permitted(true,true);
    private static Set<String> permitted(boolean call, boolean review) {
        var s = new HashSet<>(COMMON);
        if (call) {
            s.addAll(CALL);
            s.addAll(NUMERIC);
        }
        if (review) s.addAll(REVIEW);
        return Set.copyOf(s);
    }

    static int run(PlinkToolsCli.Parsed parsed, PrintStream output, PrintStream error) {
        var o = parsed.options();
        var warnings = new ArrayList<String>();
        int[] code = {0};
        try {
            String op = required(o,"operation");
            if (!Set.of("call","review").contains(op)) throw new IOException("Select --operation call or review");
            boolean call = op.equals("call");
            PlinkToolsCli.validateOptions(o,permitted(call,!call));
            String home = o.getOrDefault("home",System.getenv("JLINALG_PLINK_HOME"));
            if (call && home != null && !home.isBlank()) {
                Path path = Path.of(home).toAbsolutePath().normalize();
                Path dest = Path.of(required(o,"out")).toAbsolutePath().normalize();
                if (dest.startsWith(path) || path.startsWith(dest))
                    throw new IOException("Choose a separate output directory outside the PLINK home");
            }
            externalTransaction(o,"plink-tools blocks",(root,m) -> {
                Path dir = Files.createDirectory(root.resolve("work"));
                m.put("blocks_operation",op);
                if (parsed.recipeSha256() != null) m.put("options_file_sha256",parsed.recipeSha256());
                try {
                    var inputs = new LinkedHashMap<Path,String>();
                    Path targets = o.containsKey("targets") ? pin(Path.of(required(o,"targets")),inputs) : null;
                    if (call) call(o,home,dir,targets,m,warnings);
                    else {
                        Path prefix = Path.of(required(o,"reports")).toAbsolutePath().normalize();
                        Path bim = pin(Path.of(required(o,"bim")),inputs);
                        pin(Path.of(prefix+".blocks"),inputs);
                        pin(Path.of(prefix+".blocks.det"),inputs);
                        m.put("engine","java-review");
                        PlinkBlockReport.read(prefix,bim,null,targets,o.get("region"),dir,m,warnings);
                    }
                    var hashes = new LinkedHashMap<String,String>();
                    for (var e : inputs.entrySet()) {
                        if (!hash(e.getKey()).equals(e.getValue())) throw new IOException("Source changed. Restore original reports");
                        hashes.put(e.getKey().toString(),e.getValue());
                    }
                    m.put("review_inputs_sha256",hashes);
                } catch (InterruptedException ex) {
                    Thread.currentThread().interrupt();
                    throw ex;
                } catch (PlinkRuntime.Unavailable ex) {
                    code[0] = 3;
                    warnings.add("SKIP3. " + ex.getMessage() + ". " + PlinkRuntime.setup());
                } catch (VariantScoreAnalysis.Unavailable ex) {
                    code[0] = 3;
                    warnings.add("SKIP3. " + ex.getMessage() + ". Check prerequisites and retry in a new directory.");
                } catch (Exception ex) {
                    code[0] = 2;
                    warnings.add("FAIL2. " + ex.getMessage() + ". Check inputs, options and retained logs. Retry in a new directory.");
                }
                try (var files = Files.list(dir)) {
                    for (var f : files.toList()) {
                        String name = f.getFileName().toString();
                        if (code[0] == 0 || name.endsWith(".log") || name.endsWith(".stdout") || name.endsWith(".stderr"))
                            Files.move(f,root.resolve(name));
                    }
                }
                removeTree(dir);
                String status = code[0] == 3 ? "skipped" : code[0] == 2 ? "failed" :
                        warnings.isEmpty() ? "completed" : "completed-with-warnings";
                m.put("analysis_status",status);
                m.put("warnings",warnings);
                Files.writeString(root.resolve("analysis-status.json"),
                        "{\"status\":\""+status+"\",\"exit_code\":"+code[0]+"}\n");
                if (!warnings.isEmpty()) Files.writeString(root.resolve("WARNINGS.md"),
                        "# PLINK blocks " + status + "\n\n" + String.join("\n\n",warnings) + "\n");
            });
            warnings.forEach(error::println);
            if (code[0] == 0) output.println("Wrote block analysis to "+o.get("out"));
            return code[0];
        } catch (Exception ex) {
            error.println("FAIL2. "+ex.getMessage()+". Review plink-tools --task blocks --help.");
            return 2;
        }
    }

    private static Path pin(Path file, Map<Path,String> inputs) throws IOException {
        Path p = file.toAbsolutePath().normalize();
        if (!Files.isRegularFile(p)) throw new VariantScoreAnalysis.Unavailable("Restore " + p);
        // Zero blocks is a valid outcome with a zero-byte .blocks file and a header-only .blocks.det.
        inputs.put(p,hash(p));
        return p;
    }

    private static boolean choice(Map<String,String> o, String key, String normal, String alternative) throws IOException {
        String value = o.getOrDefault(key,normal);
        if (!value.equals(normal) && !value.equals(alternative))
            throw new IOException("Choose --"+key+" "+normal+" or "+alternative);
        return value.equals(alternative);
    }

    private static String numeric(Map<String,String> o, String key) throws IOException {
        String s = required(o,key);
        double max = switch (key) {
            case "blocks-max-kb" -> 2_147_483;
            case "blocks-min-maf" -> .5;
            default -> 1;
        };
        try {
            BigDecimal x = new BigDecimal(s);
            boolean positive = key.equals("blocks-max-kb") || key.equals("hwe");
            if (x.signum() >= (positive ? 1 : 0) && x.compareTo(BigDecimal.valueOf(max)) <= 0
                    && (x.signum() == 0 || x.doubleValue() != 0)) return s;
        } catch (NumberFormatException ignored) { }
        throw new IOException("Invalid --"+key+" value. Check the range and use decimal notation");
    }

    private static void call(Map<String,String> o, String home, Path dir, Path targets,
                             Map<String,Object> m, List<String> warnings) throws Exception {
        boolean p235 = choice(o,"profile","standard","p235");
        boolean unlimited = choice(o,"small-span","default","unlimited");
        required(o,"phenotype");
        boolean ignore = choice(o,"phenotype","require","ignore");
        if (p235 && (!ignore || !o.containsKey("hwe") || o.containsKey("blocks-min-maf")))
            throw new IOException("For p235 choose --phenotype ignore and --hwe P. Remove --blocks-min-maf for strict MAF > 5%");
        Path prefix = Path.of(required(o,"bfile")).toAbsolutePath().normalize();
        var args = new ArrayList<>(List.of("--bfile",prefix.toString(),"--autosome","--blocks"));
        if (ignore) args.add("no-pheno-req");
        if (unlimited) args.add("no-small-max-span");
        for (String key : NUMERIC) if (o.containsKey(key)) args.addAll(List.of("--"+key,numeric(o,key)));
        if (o.containsKey("hwe")) args.addAll(List.of("--hwe",numeric(o,"hwe"),"include-nonctrl"));
        if (home == null || home.isBlank()) throw new PlinkRuntime.Unavailable("Missing PLINK home",null);
        var runtime = new PlinkRuntime(Path.of(home),"plink1",dir,m);
        m.put("engine","plink1");
        try (var panel = PlinkLdInputs.open(o,m,warnings)) {
            var eligible = new HashSet<String>();
            for (var marker : panel.markers()) {
                if (marker.id().contains("|") || marker.bp() < 1)
                    throw new IOException("Require positive positions and IDs without vertical bars");
                if (!p235) eligible.add(marker.id());
            }
            if (o.containsKey("keep")) selection(o,"keep",args);
            if (p235) {
                screen(panel,eligible,dir,m);
                args.addAll(List.of("--filter-founders","--extract","screened.ids"));
                warnings.add("WARNING. P235 uses your HWE threshold. The article supplies no numeric cutoff. "
                        + "Confirm the population and compare plausible thresholds before interpretation.");
            } else if (o.containsKey("extract")) selection(o,"extract",args);
            args.addAll(List.of("--memory",Integer.toString(integer(o,"memory-mib",768,640,Integer.MAX_VALUE)),
                    "--threads",Integer.toString(integer(o,"threads",1,1,1024)),"--out","result"));
            runtime.execute(args,dir,"blocks",integer(o,"timeout-seconds",3600,1,86400));
            String diagnostics = Files.readString(dir.resolve("blocks.stderr"));
            if (!diagnostics.isBlank())
                warnings.add("WARNING. PLINK wrote diagnostics. Inspect blocks.stderr and result.log. " + diagnostics.lines().findFirst().orElse(""));
            if (!Files.exists(dir.resolve("result.blocks")) && diagnostics.contains("Skipping --blocks"))
                throw new VariantScoreAnalysis.Unavailable("PLINK skipped block calling. Review founder phenotypes and "
                        + "blocks.stderr. Use --phenotype ignore only if appropriate");
            PlinkBlockReport.read(dir.resolve("result"),Path.of(prefix+".bim"),eligible,targets,o.get("region"),dir,m,warnings);
            panel.check();
            runtime.verify();
        }
    }

    private static void selection(Map<String,String> o, String key, List<String> args) throws IOException {
        Path path = Path.of(required(o,key)).toAbsolutePath().normalize();
        if (path.toString().endsWith(".gz")) throw new IOException("Supply plain text for --"+key);
        args.addAll(List.of("--"+key,path.toString()));
    }


    static String criterion(String a1, String a2, long called, long founders, long minor) {
        if (a1.length() != 1 || a2.length() != 1 || a1.equals(a2)
                || !"ACGT".contains(a1) || !"ACGT".contains(a2)) return "NON_SNP";
        if (called == 0 || 4L*called < 3L*founders) return "LOW_CALL";
        return 10L*minor > called ? "PRE_HWE" : "LOW_MAF";
    }

    private static void screen(PlinkLdInputs panel, Set<String> eligible, Path dir, Map<String,Object> m)
            throws IOException {
        var counts = new LinkedHashMap<String,Integer>();
        try (var ids = Files.newBufferedWriter(dir.resolve("screened.ids"));
             var audit = Files.newBufferedWriter(dir.resolve("screen.tsv"))) {
            audit.write("CHR\tID\tBP\tCALLED\tFOUNDERS\tMINOR_COUNT\tSTATUS\n");
            for (int i=0; i<panel.markers().size(); i++) {
                var marker = panel.markers().get(i);
                var f = panel.encoded(i).frequencies();
                long minor = Math.min(f.allele1Count(),f.allele2Count());
                String status = criterion(marker.a1(),marker.a2(),f.called(),panel.founders(),minor);
                counts.merge(status,1,Integer::sum);
                audit.write(marker.chr()+"\t"+marker.id()+"\t"+marker.bp()+"\t"+f.called()+"\t"
                        +panel.founders()+"\t"+minor+"\t"+status+"\n");
                if (status.equals("PRE_HWE")) {
                    eligible.add(marker.id());
                    ids.write(marker.id()+"\n");
                }
            }
        }
        m.put("pre_hwe_screen_counts",counts);
        if (eligible.isEmpty()) throw new IOException("No biallelic SNP passed screening. Review founder selection and allele codes");
    }
}
