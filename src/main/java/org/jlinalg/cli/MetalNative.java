/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;
import static org.jlinalg.cli.MetalPooling.*;

/** Fixed-effect meta-analysis of independent GWAS or gene summary tables. */
public final class MetalNative {
    private MetalNative() {}
    private static final String HELP = """
            metal-native --scheme stderr|samplesize --inputs FILE [FILE ...] --out NEW
              --gc off|auto|LAMBDA[,LAMBDA...]   Input GC, one value for all or one per study
              --post-gc off|auto|LAMBDA          Second pass on METAL-rounded results
            Both controls default to off. Use independent cohorts, a common hypothesis and
            harmonized marker IDs. For overlap use the original METAL workflow instead.
            Input TSV or TSV.gz header (tab-separated)
            MARKER ALLELE1 ALLELE2 EFFECT PVALUE N STDERR FREQ STRAND
            Use - for unused fields. Read primary.tsv, control.tsv, optional post-gc.tsv
            and WARNINGS.md. log10P and log10HetP are base-10 logs, at most zero.
            metalLog10HetP uses the historical tail tolerance for comparison.
            SKIP3 restore missing files. FAIL2 fix the named issue and use a new directory.
            See docs/literature/metal-native.md for examples and limits.
            """;
    private static final String INPUT = "MARKER\tALLELE1\tALLELE2\tEFFECT\tPVALUE\tN\tSTDERR\tFREQ\tSTRAND";
    private static final Pattern NUMBER = Pattern.compile("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[Ee][+-]?[0-9]+)?");
    private static final Set<String> FLAGS = Set.of("scheme","gc","post-gc","out");

    public static int run(String[] args, PrintStream out, PrintStream err) {
        try {
            var flags = Arrays.stream(args).filter(x -> !x.equals("--no-config") && !x.equals("--no-log")).toList();
            if (flags.isEmpty() || flags.contains("-h") || flags.contains("--help")) {
                out.print(HELP);
                return 0;
            }
            var inputs = new ArrayList<String>();
            var options = new ArrayList<String>();
            for (int i=0; i<flags.size(); i++) {
                if (!flags.get(i).equals("--inputs")) {
                    options.add(flags.get(i));
                    continue;
                }
                if (!inputs.isEmpty()) throw new IllegalArgumentException("Specify --inputs once");
                while (i+1 < flags.size() && !flags.get(i+1).startsWith("--")) inputs.add(flags.get(++i));
                if (inputs.isEmpty()) throw new IllegalArgumentException("--inputs needs study files");
            }
            if (inputs.isEmpty()) throw new IllegalArgumentException("Missing --inputs");
            var opts = FollowupSupport.options(options.toArray(String[]::new),FLAGS);
            for (int i=0; i<inputs.size(); i++) opts.put("study"+(i+1),inputs.get(i));
            return VariantScoreAnalysis.execute("metal-native","pool",opts,out,err,
                    (dir,manifest,warnings) -> new Job(opts,inputs.size()).run(dir,manifest,warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See metal-native --help.");
            return 2;
        }
    }

    static double decimal(String text, String field) throws IOException {
        if (!NUMBER.matcher(text).matches()) throw new IOException("Invalid " + field + " value " + text);
        double result = PhmTables.number(text,field);
        if (result == 0 && new java.math.BigDecimal(text).signum() != 0)
            throw new IOException(field + " underflow. Supply a representable value");
        return result;
    }
    private static char base(String s) throws IOException {
        if (s.length()!=1 || "ACGTacgt".indexOf(s.charAt(0))<0)
            throw new IOException("Supply distinct A/C/G/T alleles or two '-' fields for gene results");
        return Character.toLowerCase(s.charAt(0));
    }

    private static final class Job {
        final boolean stderr;
        final String[] gc;
        final String post;
        final List<Impute5Original.Pin> studies = new ArrayList<>();
        final Map<String,Marker> markers = new LinkedHashMap<>();
        Boolean paired, frequencies;
        boolean palindromes;

        Job(Map<String,String> opts, int count) throws IOException {
            stderr = switch (FollowupSupport.required(opts,"scheme").toLowerCase(Locale.ROOT)) {
                case "stderr" -> true;
                case "samplesize" -> false;
                default -> throw new IOException("Choose --scheme stderr or samplesize");
            };
            gc = opts.getOrDefault("gc","off").toLowerCase(Locale.ROOT).split(",",-1);
            if (gc.length!=1 && gc.length!=count) throw new IOException("Use one --gc value or one per input study");
            post = opts.getOrDefault("post-gc","off").toLowerCase(Locale.ROOT);
            for (int i=1; i<=count; i++) {
                var pin = PhmTables.input(opts,"study"+i);
                for (var prior : studies) if (Files.isSameFile(prior.path(),pin.path()))
                    throw new IOException("Repeated study file " + pin.path());
                studies.add(pin);
            }
        }

        Row parse(String line) throws IOException {
            String[] r = line.split("\t",-1);
            if (r.length!=9) throw new IOException("Expected exactly nine tab-separated fields");
            if (r[0].isBlank() || r[0].chars().anyMatch(c -> Character.isWhitespace(c) || Character.isISOControl(c)))
                throw new IOException("Supply a nonempty marker ID without whitespace");
            boolean dna = !r[1].equals("-") || !r[2].equals("-");
            boolean freq = !r[7].equals("-");
            if (paired!=null && paired!=dna) throw new IOException("Separate gene and allele-based results");
            if (frequencies!=null && frequencies!=freq) throw new IOException("Supply FREQ for every record or none");
            paired = dna;
            frequencies = freq;
            if (!dna && (freq || !r[8].equals("+"))) throw new IOException("For genes use FREQ=- and STRAND=+");
            if (!r[8].equals("+") && !r[8].equals("-")) throw new IOException("STRAND must be + or -");
            double n = positive(decimal(r[5],"N"),"N");
            double f = freq ? decimal(r[7],"FREQ") : Double.NaN;
            if (freq && (f<0 || f>1)) throw new IOException("FREQ outside [0,1]");
            double estimate, weight, z;
            if (stderr) {
                if (!r[4].equals("-")) throw new IOException("STDERR requires unused PVALUE=-");
                estimate = decimal(r[3],"EFFECT");
                double se = positive(decimal(r[6],"STDERR"),"STDERR");
                weight = positive(1/(se*se),"inverse variance");
                z = finite(estimate/se,"Z");
            } else {
                if (!r[6].equals("-")) throw new IOException("SAMPLESIZE requires unused STDERR=-");
                double sign = switch (r[3]) {
                    case "+" -> 1;
                    case "-" -> -1;
                    default -> decimal(r[3],"EFFECT");
                };
                double p = positive(decimal(r[4],"PVALUE"),"PVALUE");
                if (p>1) throw new IOException("PVALUE exceeds one");
                z = signedZ(sign,Math.log(p));
                weight = n;
                estimate = finite(z/Math.sqrt(n),"scaled Z");
            }
            String alleles = "";
            boolean complement = false;
            if (dna) {
                char a = base(r[1]), b = base(r[2]);
                if (a==b) throw new IOException("Identical alleles");
                if (r[8].equals("-")) { a = other(a); b = other(b); }
                palindromes |= other(a)==b;
                // Select the lexically smaller strand pair and retain the first study's display strand.
                complement = Math.min(a,b) > Math.min(other(a),other(b));
                if (complement) { a = other(a); b = other(b); }
                if (a>b) {
                    char t = a; a = b; b = t;
                    estimate = -estimate;
                    z = -z;
                    f = 1-f;
                }
                alleles = "" + a + b;
            }
            return new Row(r[0],alleles,complement,estimate,weight,z,f,n);
        }

        int read(int index, Control estimate, double lambda) throws IOException {
            var pin = studies.get(index);
            int count = 0;
            try (var reader = FollowupSupport.textReader(pin.path())) {
                if (!INPUT.equals(reader.readLine())) throw new IOException("Use the documented nine-column header in " + pin.path());
                String line;
                while ((line=reader.readLine())!=null) {
                    count = Math.incrementExact(count);
                    try {
                        var row = parse(line);
                        if (estimate!=null) estimate.add(row.z());
                        else {
                            var marker = markers.computeIfAbsent(row.id().toUpperCase(Locale.ROOT),
                                    key -> new Marker(row,studies.size()));
                            marker.add(index,row.correct(stderr,lambda));
                        }
                    } catch (IOException e) {
                        throw new IOException(pin.path() + " line " + (count+1L) + ". " + e.getMessage(),e);
                    }
                }
            }
            if (count==0) throw new IOException("No markers in " + pin.path());
            pin.check();
            return count;
        }

        void run(Path dir, Map<String,Object> manifest, List<String> warnings) throws IOException {
            manifest.put("study_sha256",studies.stream().map(Impute5Original.Pin::sha256).toList());
            manifest.put("scheme",stderr ? "STDERR" : "SAMPLESIZE");
            long rows = 0, unavailable = 0;
            try (var controls = VariantScoreAnalysis.output(dir,"control.tsv","stage","study","rows","requested","raw_lambda","applied_lambda")) {
                boolean automatic = post.equals("auto");
                for (int i=0; i<studies.size(); i++) {
                    Control control = new Control(gc[gc.length==1 ? 0 : i]);
                    int count;
                    if (control.auto()) {
                        automatic = true;
                        count = read(i,control,1);
                        double lambda = control.finish(controls,"primary",i+1,count);
                        if (read(i,null,lambda)!=count) throw new IOException("Study size changed during GC");
                    } else {
                        double lambda = control.fixed();
                        count = read(i,null,lambda);
                        control.finish(controls,"primary",i+1,count);
                    }
                    rows += count;
                }
                Control pooled = post.equals("off") ? null : new Control(post);
                try (var primary = VariantScoreAnalysis.output(dir,"primary.tsv",HEADER)) {
                    for (var marker : markers.values()) {
                        if (!marker.write(primary,stderr,true)) unavailable++;
                        if (pooled!=null && pooled.auto()) pooled.add(marker.printed(stderr).z());
                    }
                }
                if (pooled!=null) {
                    double lambda = pooled.finish(controls,"post-gc","pooled",markers.size());
                    try (var second = VariantScoreAnalysis.output(dir,"post-gc.tsv",HEADER)) {
                        for (var marker : markers.values()) {
                            Row row = marker.printed(stderr).correct(stderr,lambda);
                            Marker result = new Marker(row,1);
                            result.add(0,row);
                            result.write(second,stderr,false);
                        }
                    }
                    warnings.add("Second pass uses METAL-rounded primary inputs. Use primary.tsv for Q, I-squared and original directions.");
                }
                if (automatic) warnings.add("Automatic genomic control uses all supplied markers. Check that this is a representative genome-wide set and review control.tsv before interpretation.");
            }
            if (unavailable>0) warnings.add(unavailable + " historical tail estimates underflowed or did not converge. Use log10HetP and retain the NA comparison values.");
            if (palindromes) warnings.add("Palindromic markers present. Verify effect alleles and strands in each cohort. Frequencies do not resolve orientation automatically.");
            for (var pin : studies) pin.check();
            manifest.put("historical_tails_unavailable",unavailable);
            manifest.put("input_rows",rows);
            manifest.put("marker_count",markers.size());
            manifest.put("frequencies",frequencies);
            manifest.put("paired_alleles",paired);
            manifest.put("independent_cohorts_required",true);
        }
    }
}
