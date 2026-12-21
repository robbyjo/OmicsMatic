/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Anonymous human mitochondrial summary review and R036 minor variant sharing. */
final class MitoHpcCli {
    private MitoHpcCli() {}

    private static final String HELP = """
            mitohpc mgatk --help
              Count P144 mitochondrial alleles and test expression associations.
            mitohpc quality --input evidence.tsv[.gz] --out NEW
              Check existing human summary records across the three MitoHPC defaults.
              Supply id, depth, fraction, minimum, mean, copy_number, discordant_max,
              numt_max, haplocheck and contamination. Preserve numeric text exactly.
            mitohpc sharing --input pairs.tsv[.gz] [--reference calibration.tsv] --out NEW
              Use anonymous 3 by 3 count tables with id, degree and n00 through n22.
              Compare R036 binary sharing with the public THORIN union statistic.
              Optional independent calibration table needs degree, side and mvs.
            No raw data, individual identifiers, clinical inference or family identification.
            SKIP3 missing file. FAIL2 invalid summary. Inspect WARNINGS.md and
            analysis-status.json. See docs/literature/mitohpc.md for definitions.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length > 0 && args[0].equals("mgatk")) return MgatkCli.run(args,out,err);
        if (args.length==0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            String op = args[0];
            require(op.equals("quality") || op.equals("sharing"),"Choose quality or sharing");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    op.equals("quality") ? Set.of("input","out") : Set.of("input","reference","out"));
            return VariantScoreAnalysis.execute("mitohpc",op,opts,out,err,(dir,m,warnings)->{
                var pin = input(opts,"input");
                m.put("input_sha256",pin.sha256());
                m.put("study","R036");
                var totals = new LinkedHashMap<String,Integer>();
                if (op.equals("quality")) {
                    m.put("mitohpc","fe5a733c4c16a325c016507ab6e3cd1475e18e77");
                    quality(pin.path(),dir,totals,warnings);
                } else {
                    m.put("thorin","76ece99787ef1be60cf63857d9fbd7d6d04865b8");
                    var reference = new TreeMap<Integer,Calibration>();
                    if (opts.containsKey("reference")) {
                        var ref = input(opts,"reference");
                        m.put("reference_sha256",ref.sha256());
                        require(!ref.sha256().equals(pin.sha256()),"Supply separate calibration summaries");
                        calibrate(ref.path(),dir,reference,warnings);
                        ref.check();
                    }
                    sharing(pin.path(),dir,totals,warnings,reference);
                }
                require(totals.getOrDefault("rows",0)>0,"Supply a nonempty table");
                try (var s = output(dir,"summary.tsv","metric","count")) {
                    for (var e : totals.entrySet()) s.printRecord(e.getKey(),e.getValue());
                }
                pin.check();
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See mitohpc --help.");
            return 2;
        }
    }

    private static void require(boolean ok, String message) {
        if (!ok) throw new IllegalArgumentException(message);
    }

    private static String id(CSVRecord row, Set<String> seen) throws IOException {
        var key = field(row,"id");
        require(key.matches("[a-zA-Z0-9_][a-zA-Z0-9_.-]{0,79}") && !key.equals("NA") && seen.add(key),
                "Expected unique anonymous id at row " + row.getRecordNumber());
        return key;
    }

    private static void tally(Map<String,Integer> totals, String key, boolean hit) {
        totals.merge(key,hit ? 1 : 0,Math::addExact);
    }

    private static int count(CSVRecord r, String key) throws IOException {
        String s = field(r,key);
        require(s.matches("[0-9]{1,9}"),"Invalid count in " + key + " at row " + r.getRecordNumber());
        return Integer.parseInt(s);
    }

    private static double decimal(CSVRecord r, String key, boolean fraction) throws IOException {
        String s = field(r,key);
        require(s.matches("(?:0|[1-9][0-9]{0,8})(?:[.][0-9]{1,16})?"),"Use decimal notation in " + key);
        double v = number(s,key);
        require(!fraction || v <= 1,"Expected a fraction for " + key);
        return v;
    }

    private static int degree(CSVRecord r) throws IOException {
        int k = count(r,"degree");
        require(k>=2 && k<=4,"Supply relatedness degree 2, 3 or 4");
        return k;
    }

    private static void quality(Path source, Path dir, Map<String,Integer> totals,
                                List<String> warnings) throws IOException {
        var seen = new HashSet<String>();
        try (var rows = open(source,"id","depth","fraction","minimum","mean","copy_number",
                             "discordant_max","numt_max","haplocheck","contamination");
             var f = output(dir,"quality.tsv","id","percent","state","reported_fraction",
                            "low_minimum","low_mean","low_copy_number","discordant","multiple_numt",
                            "haplocheck_fail","flagged")) {
            for (var r : rows) {
                String key = id(r,seen);
                int depth = count(r,"depth");
                double af = decimal(r,"fraction",true);
                int minimum = count(r,"minimum");
                double mean = decimal(r,"mean",false);
                double cn = decimal(r,"copy_number",false);
                require(mean>=minimum,"Mean below minimum for " + key);
                boolean discordant = count(r,"discordant_max") > 1;
                boolean multiple = count(r,"numt_max") > 1;
                String check = field(r,"haplocheck");
                require(check.equals("YES") || check.equals("NO"),"Use YES or NO for haplocheck");
                double contamination = decimal(r,"contamination",true);
                // Perl truth testing distinguishes a literal "0" from "0.0".
                boolean zero = field(r,"fraction").equals("0");
                boolean useMean = !field(r,"mean").equals("0");
                boolean useCopy = !field(r,"copy_number").equals("0");
                boolean lowMin = useMean && minimum < 100;
                boolean lowMean = useMean && mean < 500;
                tally(totals,"rows",true);
                tally(totals,"depth_below_50",depth<50);
                tally(totals,"literal_zero_rows",zero || !useMean || !useCopy);
                for (int p : new int[]{3,5,10}) {
                    double cutoff = p/100.0;
                    boolean lowCopy = useCopy && cn < 300.0/(p+1);
                    boolean failed = check.equals("YES") && contamination > cutoff;
                    boolean flagged = lowMin || lowMean || lowCopy || discordant || multiple || failed;
                    boolean kept = depth>=50 && (zero || af>=cutoff);
                    boolean full = zero || af>1-cutoff;
                    String state = depth<50 ? "low-depth" : !kept ? "below-cutoff" : full ? "full" : "partial";
                    f.printRecord(key,p,state,kept ? (full ? "1" : field(r,"fraction")) : "NA",
                            lowMin,lowMean,lowCopy,discordant,multiple,failed,flagged);
                    tally(totals,"retained_" + p,kept);
                    tally(totals,"flagged_" + p,flagged);
                    tally(totals,"flagged_retained_" + p,flagged && kept);
                }
            }
        }
        if (totals.getOrDefault("literal_zero_rows",0)>0)
            warnings.add("Literal 0 triggers source defaults. Fraction 0 becomes 1 and mean or copy number 0 skips its checks. Verify original numeric text.");
        if (totals.getOrDefault("flagged_3",0)+totals.getOrDefault("flagged_5",0)+totals.getOrDefault("flagged_10",0)>0)
            warnings.add("Review flagged rows. The pinned MitoHPC script retains flagged observations that pass the numerical thresholds.");
    }

    private record Side(int initial, double[] values) {
        static Side fit(List<Double> raw) {
            require(!raw.isEmpty(),"Both reference sides must be represented within each degree");
            double[] x = raw.stream().mapToDouble(Double::doubleValue).sorted().toArray();
            double lo = quartile(x,0.25), hi = quartile(x,0.75);
            double margin = 5*(hi-lo);
            return new Side(x.length,Arrays.stream(x).filter(v->v>=lo-margin && v<=hi+margin).toArray());
        }

        private static double quartile(double[] sorted, double p) {
            double position = p*(sorted.length-1);
            int a = (int) position;
            double h = position-a;
            return h==0 ? sorted[a] : (1-h)*sorted[a]+h*sorted[a+1];
        }

        double mass(double value, boolean upper) {
            int lo=0, hi=values.length;
            while (lo<hi) {
                int mid=(lo+hi)>>>1;
                if (values[mid]<value || (!upper && values[mid]==value)) lo=mid+1;
                else hi=mid;
            }
            return (upper ? values.length-lo : lo)/(double)values.length;
        }

        double first() { return values[0]; }
        double last() { return values[values.length-1]; }
    }

    private record Tail(double maternal, double paternal, boolean clipped) {}
    private record Calibration(Side m, Side p) {
        Tail evaluate(double x) {
            double upper = Math.min(x,Math.max(m.last(),p.last()));
            double lower = Math.max(x,Math.min(m.first(),p.first()));
            double tm = m.mass(upper,true), tp = p.mass(lower,false);
            return new Tail(tm/(tm+p.mass(upper,true)),tp/(tp+m.mass(lower,false)),x!=upper || x!=lower);
        }
    }

    private static void calibrate(Path source, Path dir, Map<Integer,Calibration> ref, List<String> warnings)
            throws IOException {
        var raw = new TreeMap<Integer,Map<String,List<Double>>>();
        try (var rows = open(source,"degree","side","mvs")) {
            for (var r : rows) {
                String side = field(r,"side");
                require(side.equals("maternal") || side.equals("paternal"),"Use maternal or paternal reference labels");
                raw.computeIfAbsent(degree(r),k->new HashMap<>()).computeIfAbsent(side,s->new ArrayList<>())
                        .add(decimal(r,"mvs",true));
            }
        }
        require(!raw.isEmpty(),"Supply a nonempty calibration table");
        try (var f = output(dir,"calibration.tsv","degree","side","initial","retained","minimum","maximum")) {
            for (var e : raw.entrySet()) {
                Side m = Side.fit(e.getValue().getOrDefault("maternal",List.of()));
                Side p = Side.fit(e.getValue().getOrDefault("paternal",List.of()));
                ref.put(e.getKey(),new Calibration(m,p));
                f.printRecord(e.getKey(),"maternal",m.initial,m.values.length,m.first(),m.last());
                f.printRecord(e.getKey(),"paternal",p.initial,p.values.length,p.first(),p.last());
                if (Math.min(m.values.length,p.values.length)<4)
                    warnings.add("Sparse calibration for degree " + e.getKey() + ". Review reference sizes.");
            }
        }
        warnings.add("Tail ratios describe the supplied reference distribution only. They cannot establish individual relationships.");
    }

    private static void sharing(Path source, Path dir, Map<String,Integer> totals,
                                List<String> warnings, Map<Integer,Calibration> reference) throws IOException {
        var seen = new HashSet<String>();
        try (var rows = open(source,"id","degree","n00","n01","n02","n10","n11","n12","n20","n21","n22");
             var f = output(dir,"sharing.tsv","id","degree","total","union","different","paper_binary_mvs",
                            "thorin_mvs","maternal_upper","paternal_lower","max_tail","clipped")) {
            for (var r : rows) {
                String key = id(r,seen);
                int k = degree(r);
                long total=0, union=0, diff=0;
                boolean binary=true;
                for (int i=0;i<3;i++) for (int j=0;j<3;j++) {
                    int n = count(r,"n"+i+j);
                    total+=n;
                    if (i+j>0) union+=n;
                    if (i!=j) diff+=n;
                    if ((i==2 || j==2) && n>0) binary=false;
                }
                require(total>0,"No observations for " + key);
                var cal = reference.get(k);
                require(reference.isEmpty() || cal!=null,"Missing calibration for degree " + k);
                double mvs = union==0 ? Double.NaN : 1-diff/(double)union;
                var result = union>0 && cal!=null ? cal.evaluate(mvs) : null;
                f.printRecord(key,k,total,union,diff,binary ? count(r,"n11")/(double)total : "NA",
                        union>0 ? mvs : "NA", result==null ? "NA" : result.maternal,
                        result==null ? "NA" : result.paternal,
                        result==null ? "NA" : Math.max(result.maternal,result.paternal),
                        result==null ? "NA" : result.clipped);
                tally(totals,"rows",true);
                tally(totals,"nonbinary",!binary);
                tally(totals,"empty_union",union==0);
                tally(totals,"denominators_differ",union!=total);
                tally(totals,"clipped",result!=null && result.clipped);
            }
        }
        if (totals.getOrDefault("empty_union",0)>0) warnings.add("Empty unions have undefined THORIN sharing and tails.");
        if (totals.getOrDefault("nonbinary",0)>0) warnings.add("The article score needs binary counts. Rows with category 2 report NA for that column.");
        if (totals.getOrDefault("denominators_differ",0)>0) warnings.add("THORIN removes joint zeros. Check its denominator against the article calculation.");
        if (totals.getOrDefault("clipped",0)>0) warnings.add("Some tail comparisons used the reference endpoint. Review clipped rows.");
    }
}
