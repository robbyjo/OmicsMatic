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
            metal-native --saige p191 --studies TSV --out NEW
              One binary phenotype and model per run. Header ancestry cases file (tabs).
              Supply independent forward-strand SAIGE Step 2 tables. Check studies.tsv,
              excluded.tsv, positions.tsv and WARNINGS.md. See docs/literature/metal-saige.md.
            metal-native --contrast p107 --estimates TSV --out NEW
            metal-native --contrast difference --strata FIRST,SECOND --tests N --estimates TSV --out NEW
              Estimate header COHORT MARKER ALLELE1 ALLELE2 STRAND STRATUM EFFECT STDERR (tabs).
              Pair within cohort, subtract SECOND from FIRST, then pool by inverse variance.
              P107 fixes e43+e44 minus e33 and P < 0.05/29. Check independence and effect alleles.
              For supplied cohort differences use --differences TSV with no STRATUM column instead.
              Inspect contrasts.tsv, cohorts.tsv and WARNINGS.md. See docs/literature/metal-contrast.md.
            metal-native --scheme stderr|samplesize --inputs FILE [FILE ...] --out NEW
              --statistic z   SAMPLESIZE TSV header MARKER ALLELE1 ALLELE2 Z N FREQ STRAND
              --alleles forward   Normalized A/C/G/T strings, STRAND=+, no complementation
              --gc off|auto|LAMBDA[,LAMBDA...]   Input GC, one value for all or one per study
              --post-gc off|auto|LAMBDA          Second pass on METAL-rounded results
              --overlap on --z-cutoff 1           Sequential sample-size correction (default off)
              --frequency-map FILE --frequency-study INDEX    Fill missing FREQ for one study
              --exclude-singletons-from INDEX     Additional downstream.tsv after primary pooling
              --qc-profile p130-methods|p130-results|p088|p107|p136|p162|r034
              --qc-table FILE    Supplied MARKER MAC (P130), MARKER MAF (P088/P136) or MARKER MAF N (P162)
              --total-n NUMBER   P162 stratum size. For P107 supply --major-studies EADB,FinnGen,UKB as indices
            metal-native --qc-profile PROFILE --qc-summary TSV [--total-n NUMBER] --out NEW
              Audit existing summaries. Header MARKER COHORTS MAJOR MAX_MAF MAF MAC N LOG10_HET_P
              Use - for unavailable fields. An audit never re-estimates the meta-analysis.
            Check eligibility.tsv and downstream.tsv. See docs/literature/metal-eligibility.md.
            Both controls default to off. Use a common hypothesis, aligned IDs and one-based
            study indices. For overlap, verify study order and inspect the fitted bins in overlap.tsv.
            Input TSV or TSV.gz header (tab-separated)
            MARKER ALLELE1 ALLELE2 EFFECT PVALUE N STDERR FREQ STRAND
            SAMPLESIZE may replace N with two columns CASES and CONTROLS for effective N.
            Use - for unused fields. Read primary.tsv, control.tsv, optional post-gc.tsv
            and WARNINGS.md. log10P and log10HetP are base-10 logs, at most zero.
            metalLog10HetP uses the historical tail tolerance for comparison.
            SKIP3 restore missing files. FAIL2 fix the named issue and use a new directory.
            See docs/literature/metal-native.md for examples and limits.
            """;
    static final String INPUT = "MARKER\tALLELE1\tALLELE2\tEFFECT\tPVALUE\tN\tSTDERR\tFREQ\tSTRAND";
    private static final Pattern NUMBER = Pattern.compile("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[Ee][+-]?[0-9]+)?");
    private static final Set<String> FLAGS = Set.of("scheme","gc","post-gc","out","statistic","alleles",
            "overlap","z-cutoff","frequency-map","frequency-study","exclude-singletons-from",
            "qc-profile","qc-table","total-n","major-studies","qc-summary");

    public static int run(String[] args, PrintStream out, PrintStream err) {
        try {
            var flags = Arrays.stream(args).filter(x -> !x.equals("--no-config") && !x.equals("--no-log")).toList();
            if (flags.isEmpty() || flags.contains("-h") || flags.contains("--help")) {
                out.print(MetalCnv.HELP);
                out.print(MetalSensitivity.HELP);
                out.print(HELP);
                return 0;
            }
            if (flags.contains("--cnv")) {
                var opts = FollowupSupport.options(flags.toArray(String[]::new),MetalCnv.OPTIONS);
                return VariantScoreAnalysis.execute("metal-native","cnv",opts,out,err,
                        (dir,meta,warnings) -> MetalCnv.run(opts,dir,meta,warnings));
            }
            if (flags.contains("--cohorts")) {
                var opts = FollowupSupport.options(flags.toArray(String[]::new),MetalSensitivity.OPTIONS);
                return VariantScoreAnalysis.execute("metal-native","cohorts",opts,out,err,
                        (dir,meta,warnings) -> MetalSensitivity.run(opts,dir,meta,warnings));
            }
            if (flags.contains("--saige")) {
                var opts = FollowupSupport.options(flags.toArray(String[]::new),Set.of("saige","studies","out"));
                return VariantScoreAnalysis.execute("metal-native","saige",opts,out,err,
                        (dir,meta,warnings) -> {
                            var pool = MetalSaige.prepare(opts,dir,meta,warnings);
                            new Job(pool,pool.size()-1).run(dir,meta,warnings);
                        });
            }
            if (flags.contains("--contrast")) {
                var opts = FollowupSupport.options(flags.toArray(String[]::new),
                        Set.of("contrast","estimates","differences","out","strata","tests"));
                return VariantScoreAnalysis.execute("metal-native","contrast",opts,out,err,
                        (dir,meta,warnings) -> MetalContrast.execute(opts,dir,meta,warnings));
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
            var opts = FollowupSupport.options(options.toArray(String[]::new),FLAGS);
            if (opts.containsKey("qc-summary")) {
                if (opts.containsKey("statistic") || opts.containsKey("alleles"))
                    throw new IllegalArgumentException("Input modes do not apply to --qc-summary");
                if (!inputs.isEmpty()) throw new IllegalArgumentException("Choose --inputs or --qc-summary");
                return VariantScoreAnalysis.execute("metal-native","qc-summary",opts,out,err,
                        (dir,manifest,warnings) -> MetalQcTable.audit(opts,dir,manifest,warnings));
            }
            if (inputs.isEmpty()) throw new IllegalArgumentException("Missing --inputs");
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

    record Orientation(String alleles, boolean complement, boolean swap) {}

    static Orientation orientation(String first, String second, String strand) throws IOException {
        char a = base(first), b = base(second);
        if (a==b) throw new IOException("Identical alleles");
        if (strand.equals("-")) { a=other(a); b=other(b); }
        else if (!strand.equals("+")) throw new IOException("STRAND must be + or -");
        boolean complement = Math.min(a,b)>Math.min(other(a),other(b));
        if (complement) { a=other(a); b=other(b); }
        return new Orientation(a>b ? ""+b+a : ""+a+b,complement,a>b);
    }

    static double effective(String cases, String controls) throws IOException {
        double a = positive(decimal(cases,"CASES"),"CASES");
        double b = positive(decimal(controls,"CONTROLS"),"CONTROLS");
        if (Math.rint(a)!=a || Math.rint(b)!=b || Math.max(a,b)>9007199254740991L)
            throw new IOException("Supply whole numbers of cases and controls");
        return 4*a*b/(a+b);
    }

    static final class Job {
        final boolean stderr;
        final MetalInputMode mode;
        final String[] gc;
        final String post;
        final List<Impute5Original.Pin> studies = new ArrayList<>();
        final Map<String,Marker> markers = new LinkedHashMap<>();
        Boolean paired, frequencies;
        boolean palindromes;
        final boolean overlap;
        final double cutoff;
        final int exclude;
        final MetalEligibility qc;
        final MetalFrequencyMap reference;
        final Set<Integer> countStudies = new LinkedHashSet<>();

        Job(Map<String,String> opts, int count) throws IOException {
            stderr = switch (FollowupSupport.required(opts,"scheme").toLowerCase(Locale.ROOT)) {
                case "stderr" -> true;
                case "samplesize" -> false;
                default -> throw new IOException("Choose --scheme stderr or samplesize");
            };
            mode = MetalInputMode.of(opts,stderr);
            overlap = switch (opts.getOrDefault("overlap","off").toLowerCase(Locale.ROOT)) {
                case "on" -> true;
                case "off" -> false;
                default -> throw new IOException("Choose --overlap on or off");
            };
            if (overlap && (stderr || count<2))
                throw new IOException("Overlap requires --scheme samplesize and at least two studies");
            if (!overlap && opts.containsKey("z-cutoff")) throw new IOException("--z-cutoff requires --overlap on");
            cutoff = positive(decimal(opts.getOrDefault("z-cutoff","1"),"Z cutoff"),"Z cutoff");
            exclude = opts.containsKey("exclude-singletons-from")
                    ? PhmTables.positive(opts.get("exclude-singletons-from"),"exclude-singletons-from") : 0;
            if (exclude>count) throw new IOException("Singleton exclusion study index exceeds the input count");
            reference = opts.containsKey("frequency-map") || opts.containsKey("frequency-study")
                    ? new MetalFrequencyMap(opts,count,mode) : null;
            gc = opts.getOrDefault("gc","off").toLowerCase(Locale.ROOT).split(",",-1);
            if (gc.length!=1 && gc.length!=count) throw new IOException("Use one --gc value or one per input study");
            post = opts.getOrDefault("post-gc","off").toLowerCase(Locale.ROOT);
            for (int i=1; i<=count; i++) {
                var pin = PhmTables.input(opts,"study"+i);
                for (var prior : studies) if (Files.isSameFile(prior.path(),pin.path()))
                    throw new IOException("Repeated study file " + pin.path());
                studies.add(pin);
            }
            qc = MetalEligibility.create(opts,studies,stderr,overlap);
        }

        Row parse(String line, int index, boolean counts, boolean submitting) throws IOException {
            String[] r = line.split("\t",-1);
            if (mode.signedZ()) {
                if (r.length!=(counts ? 8 : 7))
                    throw new IOException("Expected Z, N (or CASES and CONTROLS), FREQ and STRAND after alleles");
                String n = counts ? Double.toString(effective(r[4],r[5])) : r[4];
                r = new String[]{r[0],r[1],r[2],r[3],"-",n,"-",r[r.length-2],r[r.length-1]};
            } else if (counts) {
                if (r.length!=10) throw new IOException("Expected ten tab-separated fields including CASES and CONTROLS");
                r[5] = Double.toString(effective(r[5],r[6]));
                System.arraycopy(r,7,r,6,3);
                r = Arrays.copyOf(r,9);
            }
            if (r.length!=9) throw new IOException("Expected exactly nine tab-separated fields");
            if (r[0].isBlank() || r[0].chars().anyMatch(c -> Character.isWhitespace(c) || Character.isISOControl(c)))
                throw new IOException("Supply a nonempty marker ID without whitespace");
            boolean dna = !r[1].equals("-") || !r[2].equals("-");
            if (!dna && mode.forward()) throw new IOException("--alleles forward requires DNA alleles");
            boolean fill = r[7].equals("-") && reference!=null && reference.targets(index);
            boolean freq = fill || !r[7].equals("-");
            if (paired!=null && paired!=dna) throw new IOException("Separate gene and allele-based results");
            if (frequencies!=null && frequencies!=freq) throw new IOException("Supply FREQ for every record or none");
            paired = dna;
            frequencies = freq;
            if (!dna && (freq || !r[8].equals("+"))) throw new IOException("For genes use FREQ=- and STRAND=+");
            if (!r[8].equals("+") && !r[8].equals("-")) throw new IOException("STRAND must be + or -");
            double n = positive(decimal(r[5],"N"),"N");
            double f = freq && !fill ? decimal(r[7],"FREQ") : Double.NaN;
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
                if (mode.signedZ()) z = decimal(r[3],"Z");
                else {
                    double sign = switch (r[3]) {
                        case "+" -> 1;
                        case "-" -> -1;
                        default -> decimal(r[3],"EFFECT");
                    };
                    double p = positive(decimal(r[4],"PVALUE"),"PVALUE");
                    if (p>1) throw new IOException("PVALUE exceeds one");
                    z = signedZ(sign,Math.log(p));
                }
                weight = n;
                estimate = finite(z/Math.sqrt(n),"scaled Z");
                if (mode.signedZ() && estimate==0 && z!=0)
                    throw new IOException("Scaled Z underflow. Check Z and sample size");
            }
            String alleles = "";
            boolean complement = false;
            if (dna) {
                var oriented = mode.orientation(r[1],r[2],r[8]);
                alleles = oriented.alleles();
                complement = oriented.complement();
                palindromes |= MetalInputMode.palindromic(alleles);
                if (oriented.swap()) {
                    estimate = -estimate;
                    z = -z;
                    f = 1-f;
                }
                if (fill) f = reference.lookup(r[0],alleles,submitting);
            }
            return new Row(r[0],alleles,complement,estimate,weight,z,f,n);
        }

        int read(int index, Control estimate, double lambda, MetalOverlap fit) throws IOException {
            return read(index,estimate,lambda,fit,false);
        }

        int read(int index, Control estimate, double lambda, MetalOverlap fit, boolean screen) throws IOException {
            var pin = studies.get(index);
            int count = 0, used = 0;
            try (var reader = FollowupSupport.textReader(pin.path())) {
                String header = reader.readLine();
                String expected = mode.header();
                boolean counts = expected.replace("\tN\t","\tCASES\tCONTROLS\t").equals(header);
                if (counts && stderr) throw new IOException("CASES and CONTROLS require --scheme samplesize");
                if (counts) countStudies.add(index+1);
                if (!counts && !expected.equals(header)) throw new IOException("Use the documented input header in " + pin.path());
                String line;
                while ((line=reader.readLine())!=null) {
                    count = Math.incrementExact(count);
                    try {
                        var row = parse(line,index,counts,estimate==null && (fit==null || fit.estimated()));
                        if (qc != null) {
                            if (row.alleles().isEmpty()) throw new IOException("Study QC profiles require SNP alleles");
                            if (screen) { qc.observe(row,index,line); continue; }
                            if (qc.early() && !qc.admitted(row)) continue;
                        }
                        used++;
                        if (estimate!=null) { estimate.add(row.z()); continue; }
                        Row adjusted = row.correct(stderr,lambda);
                        String key = row.id().toUpperCase(Locale.ROOT);
                        Marker prior = markers.get(key);
                        if (fit!=null && !fit.estimated()) { fit.observe(prior,adjusted); continue; }
                        var marker = markers.computeIfAbsent(key,k -> new Marker(row,studies.size()));
                        if (overlap) marker.addOverlap(index,adjusted,fit==null ? 0 : fit.correlation(prior,adjusted));
                        else marker.add(index,adjusted);
                    } catch (IOException e) {
                        throw new IOException(pin.path() + " line " + (count+1L) + ". " + e.getMessage(),e);
                    }
                }
            }
            if (count==0) throw new IOException("No markers in " + pin.path());
            pin.check();
            return screen ? count : used;
        }

        void run(Path dir, Map<String,Object> manifest, List<String> warnings) throws IOException {
            manifest.put("study_sha256",studies.stream().map(Impute5Original.Pin::sha256).toList());
            mode.describe(manifest,warnings);
            manifest.put("scheme",stderr ? "STDERR" : "SAMPLESIZE");
            long rows = 0, unavailable = 0, outside = 0, excluded = 0;
            int bins = 0;
            boolean early = qc != null && qc.early();
            long submitted = 0;
            if (early) {
                for (int i=0; i<studies.size(); i++) submitted += read(i,null,1,null,true);
            }
            try (var controls = VariantScoreAnalysis.output(dir,"control.tsv","stage","study","rows","requested","raw_lambda","applied_lambda");
                 var fits = overlap ? VariantScoreAnalysis.output(dir,"overlap.tsv","study","lower_weight","upper_weight","markers","fitted","rho") : null) {
                boolean automatic = post.equals("auto");
                for (int i=0; i<studies.size(); i++) {
                    Control control = new Control(gc[gc.length==1 ? 0 : i]);
                    int counted = 0;
                    double lambda;
                    if (control.auto()) {
                        automatic = true;
                        counted = read(i,control,1,null);
                        if (counted == 0) {
                            controls.printRecord("primary",i+1,0,"auto",NA,NA);
                            warnings.add("Study " + (i+1) + " has no markers after screening. Its automatic GC was skipped.");
                            continue;
                        }
                        lambda = control.finish(controls,"primary",i+1,counted);
                    } else lambda = control.fixed();
                    MetalOverlap fit = null;
                    if (overlap && i>0) {
                        fit = new MetalOverlap(cutoff);
                        int scanned = read(i,null,lambda,fit);
                        if (counted!=0 && counted!=scanned) throw new IOException("Study changed during GC");
                        counted = scanned;
                        bins += fit.estimate(i+1,fits,warnings);
                    }
                    int count = read(i,null,lambda,fit);
                    if (counted!=0 && counted!=count) throw new IOException("Study changed during pooling");
                    if (!control.auto()) control.finish(controls,"primary",i+1,count);
                    rows += count;
                }
                if (overlap && bins==0)
                    throw new IOException("No common markers for overlap estimation. Check IDs or choose independent pooling");
                Control pooled = post.equals("off") ? null : new Control(post);
                String[] header = HEADER;
                if (overlap) {
                    header = Arrays.copyOf(HEADER,HEADER.length+1);
                    header[HEADER.length] = "N";
                }
                try (var primary = VariantScoreAnalysis.output(dir,"primary.tsv",header);
                     var subset = exclude==0 && qc==null ? null : VariantScoreAnalysis.output(dir,"downstream.tsv",header);
                     var ledger = qc==null ? null : VariantScoreAnalysis.output(dir,"eligibility.tsv",MetalEligibility.HEADER)) {
                    if (qc!=null) qc.before(ledger);
                    for (var marker : markers.values()) {
                        if (!marker.write(primary,stderr,true,overlap)) unavailable++;
                        if (overlap && marker.outsideRange()) outside++;
                        if (qc!=null) {
                            if (qc.retain(marker,ledger)) marker.write(subset,stderr,true,overlap);
                        } else if (subset!=null) {
                            if (marker.onlyIn(exclude-1)) excluded++;
                            else marker.write(subset,stderr,true,overlap);
                        }
                        if (pooled!=null && pooled.auto()) pooled.add(marker.printed(stderr).z());
                    }
                }
                if (pooled!=null) {
                    double lambda;
                    if (markers.isEmpty() && pooled.auto()) {
                        controls.printRecord("post-gc","pooled",0,"auto",NA,NA);
                        warnings.add("Automatic post-GC skipped because no markers passed screening.");
                        lambda = 1;
                    } else lambda = pooled.finish(controls,"post-gc","pooled",markers.size());
                    try (var second = VariantScoreAnalysis.output(dir,"post-gc.tsv",HEADER)) {
                        for (var marker : markers.values()) {
                            Row row = marker.printed(stderr).correct(stderr,lambda);
                            Marker result = new Marker(row,1);
                            result.add(0,row);
                            result.write(second,stderr,false,false);
                        }
                    }
                    warnings.add("Second pass uses METAL-rounded primary inputs. Use primary.tsv for Q, I-squared and original directions.");
                }
                if (automatic) warnings.add("Automatic genomic control uses " + (early ? "eligible markers after screening." : "all supplied markers.") + " Check that this is a representative genome-wide set and review control.tsv before interpretation.");
            }
            if (overlap) {
                manifest.put("overlap_bins",bins);
                manifest.put("z_cutoff",cutoff);
                manifest.put("frequency_below_minimum",outside);
                warnings.add("Overlap correction is sequential. Verify study order and overlap.tsv. N is corrected sample size. Weight is the pooling denominator.");
                if (outside>0) warnings.add("Overlap-adjusted frequency below the observed minimum for " + outside
                        + " markers. The historical Freq1 denominator includes the overlap term. Check cohort frequencies before downstream use.");
            }
            if (exclude!=0) {
                manifest.put("excluded_singletons",excluded);
                warnings.add("downstream.tsv excludes " + excluded + " markers unique to study " + exclude
                        + " after primary pooling. Primary and post-GC tables retain all markers.");
            }
            if (reference!=null) reference.check(manifest,warnings);
            manifest.put("case_control_studies",new ArrayList<>(countStudies));
            if (unavailable>0) warnings.add(unavailable + " historical tail estimates underflowed or did not converge. Use log10HetP and retain the NA comparison values.");
            if (palindromes) warnings.add("Palindromic markers present. Verify effect alleles and strands in each cohort. Frequencies do not resolve orientation automatically.");
            for (var pin : studies) pin.check();
            manifest.put("historical_tails_unavailable",unavailable);
            if (qc!=null) {
                qc.finish(manifest,warnings);
                for (var study : studies) {
                    if (!FollowupSupport.hash(study.path()).equals(study.sha256()))
                        throw new IOException("Study changed during screening. Retry with stable inputs");
                    study.check();
                }
                manifest.put("rows_pooled",rows);
            }
            manifest.put("input_rows",early ? submitted : rows);
            manifest.put("marker_count",markers.size());
            manifest.put("frequencies",frequencies);
            manifest.put("paired_alleles",paired);
            manifest.put("independent_cohorts_required",!overlap);
        }
    }
}
