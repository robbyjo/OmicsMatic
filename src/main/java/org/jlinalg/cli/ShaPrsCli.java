/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import jdistlib.Normal;
import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Two-study summary-statistic preprocessing following shaPRS 1.21. */
final class ShaPrsCli {
    private ShaPrsCli() {}
    private static final String HELP = """
            shaprs blend --proximal A --adjunct B --out NEW [--rho R] [--adjust-rho R]
              [--use-proximal-for-missing true] [--discard-ambiguous true]
              [--density-coordinates current|pre-4.4] [--pi0 VALUE]
            shaprs ibd --proximal A --adjunct B --hapmap3 IDS --rho R --out NEW
              [--adjust-rho R] [--density-coordinates current|pre-4.4] [--pi0 VALUE]
              Use whitespace files with header chr pos SNP A1 A2 Freq1.Hapmap b se p N.
              For ibd append INFO AF to each header and row. AF is the QC reference frequency.
              IDS contains one SNP per line. Fit per chromosome, select, then refit together.
              Use the appropriate sample sizes for your analysis. The two rhos default to
              the same value (zero in blend). Outputs include shaprs.tsv, meta.tsv,
              weights.tsv, audit.tsv, fits.tsv and WARNINGS.md. Check fallback rows.
            shaprs rho --cases-a N --controls-a N --cases-b N --controls-b N --shared-controls N --out NEW
            shaprs ld --weights weights.tsv --ld-a A.tsv --ld-b B.tsv --out NEW
              Supply signed LD blocks with header SNP id1 id2 ... in the weights' allele coding.
              Independent studies only. See docs/literature/shaprs.md.
            """;
    private static final String HEADER = "chr pos SNP A1 A2 Freq1.Hapmap b se p N";
    private static final Set<String> BLEND = Set.of("proximal","adjunct","rho","adjust-rho",
            "discard-ambiguous","use-proximal-for-missing","pi0","density-coordinates","out");
    private static final Set<String> IBD = Set.of("proximal","adjunct","rho","adjust-rho",
            "hapmap3","pi0","density-coordinates","out");

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")
                || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            String op = args[0];
            var allowed = switch (op) {
                case "blend" -> BLEND;
                case "ibd" -> IBD;
                case "ld" -> Set.of("weights","ld-a","ld-b","out");
                case "rho" -> Set.of("cases-a","controls-a","cases-b","controls-b","shared-controls","out");
                default -> throw new IllegalArgumentException("Expected blend, ibd, ld or rho");
            };
            var opts = options(Arrays.copyOfRange(args,1,args.length), allowed);
            return VariantScoreAnalysis.execute("shaprs", op, opts, out, err, (dir,m,w) -> {
                m.put("source_model", "shaPRS 1.21");
                switch (op) {
                    case "rho" -> sharedControls(dir, opts);
                    case "ld" -> ShaPrsLd.run(opts,dir,m,w);
                    default -> analyze(dir,opts,m,w,op.equals("ibd"));
                }
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See shaprs --help.");
            return 2;
        }
    }

    private static void sharedControls(Path dir, Map<String,String> o) throws IOException {
        for (String k : List.of("cases-a","cases-b","controls-a","controls-b","shared-controls")) required(o,k);
        double a = integer(o,"cases-a",0,1,Integer.MAX_VALUE);
        double b = integer(o,"cases-b",0,1,Integer.MAX_VALUE);
        double ca = integer(o,"controls-a",0,1,Integer.MAX_VALUE);
        double cb = integer(o,"controls-b",0,1,Integer.MAX_VALUE);
        int shared = integer(o,"shared-controls",0,0,(int)Math.min(ca,cb));
        try (var f = output(dir,"rho.tsv","rho","shared_controls")) {
            f.printRecord(shared*Math.sqrt(a*b/(ca*cb))/Math.sqrt((a+ca)*(b+cb)), shared);
        }
    }

    private record Row(String chr, long pos, String id, String effect, String other, String freq,
                       double beta, double se, double p, double n, String qc) {
        void write(VariantScoreAnalysis.TableWriter file, double b, double s, double prob, double size)
                throws IOException {
            if (!Double.isFinite(b) || !Double.isFinite(s) || s <= 0 || !(prob >= 0 && prob <= 1)
                    || !Double.isFinite(size) || size <= 0)
                throw new IOException("Invalid estimated effect, uncertainty, P or N at " + id);
            file.printRecord(chr,pos,id,effect,other,freq,b,s,prob,size);
        }
        boolean ambiguous() {
            return switch (effect + other) {
                case "AT","TA","CG","GC" -> true;
                default -> false;
            };
        }
    }

    private static double unit(String s, String name) throws IOException {
        double v = finite(s,name);
        if (v < 0 || v > 1) throw new IOException(name+" must be in [0,1]");
        return v;
    }

    static String ibdFilter(double info, double af, double n, double se) {
        if (info < .8) return "low-info";
        double sdG = Math.sqrt(2*af*(1-af));
        double sdSS = 2 / Math.sqrt(n*se*se);
        if (sdG < .05) return "low-genotype-sd";
        if (sdSS < .1 || sdSS < .5*sdG || sdSS > sdG+.1) return "inconsistent-summary-sd";
        return "";
    }

    private static Map<String,Row> read(Path file, boolean ibd) throws IOException {
        var data = new LinkedHashMap<String,Row>();
        try (var r = textReader(file)) {
            String h = r.readLine();
            String expected = HEADER + (ibd ? " INFO AF" : "");
            if (h == null || !String.join(" ",h.strip().split("\\s+")).equals(expected))
                throw new IOException("Expected header "+expected+" in "+file);
            int line = 1;
            for (String s; (s = r.readLine()) != null;) {
                line++;
                if (s.isBlank()) continue;
                String[] t = s.strip().split("\\s+");
                if (t.length != (ibd ? 12 : 10)) throw new IOException(file+" line "+line+" has wrong field count");
                String id = t[2];
                long pos = Long.parseLong(t[1]);
                if (pos <= 0 || t[0].equals(".") || t[0].equals("NA") || id.equals(".") || id.equals("NA"))
                    throw new IOException("Missing or invalid locus at "+file+" line "+line);
                if (t[3].length()!=1 || t[4].length()!=1 || !"ACGT".contains(t[3]) ||
                        !"ACGT".contains(t[4]) || t[3].equals(t[4]))
                    throw new IOException("Require two distinct uppercase SNP alleles at "+id);
                if (!t[5].equals("X")) unit(t[5],"Freq1.Hapmap at "+id);
                double b = finite(t[6],"b at "+id), se = finite(t[7],"se at "+id);
                double p = unit(t[8],"p at "+id), n = finite(t[9],"N at "+id);
                if (se <= 0 || n <= 0) throw new IOException("Require positive SE and N at "+id);
                String qc = ibd ? ibdFilter(unit(t[10],"INFO at "+id),unit(t[11],"AF at "+id),n,se) : "";
                var row = new Row(t[0],pos,id,t[3],t[4],t[5],b,se,p,n,qc);
                if (data.putIfAbsent(id,row)!=null) throw new IOException("Duplicate SNP "+id+" in "+file);
            }
        }
        if (data.isEmpty()) throw new IOException("No data in "+file);
        return data;
    }

    private static Set<String> panel(Path path) throws IOException {
        var ids = new HashSet<String>();
        try (var in = textReader(path)) {
            for (String s; (s = in.readLine()) != null;) {
                if (s.isBlank()) continue;
                String id = s.strip();
                if (id.split("\\s+").length != 1 || id.equals("SNP") || !ids.add(id))
                    throw new IOException("Use one unique SNP ID per line without a header in "+path);
            }
        }
        if (ids.isEmpty()) throw new IOException("Empty HapMap3 panel");
        return ids;
    }

    private static double tail(double z) {
        return 2*Normal.cumulative(Math.abs(z),0,1,false,false);
    }

    private static final class Pair {
        final Row a, b;
        final int sign;
        final double q, p;
        double weight;
        Pair(Row a, Row b, int sign, double rho) throws IOException {
            this.a=a; this.b=b; this.sign=sign;
            double d = a.beta-sign*b.beta;
            double v = a.se*a.se + b.se*b.se - 2*rho*a.se*b.se;
            q = d*d/v;
            if (!(v > 0) || !Double.isFinite(q) || !Double.isFinite(v))
                throw new IOException("Undefined heterogeneity statistic at "+a.id);
            p = tail(Math.sqrt(q));
        }

        void write(double rho, double adjust, VariantScoreAnalysis.TableWriter weights,
                   VariantScoreAnalysis.TableWriter meta, VariantScoreAnalysis.TableWriter blend) throws IOException {
            double x = 1/(a.se*a.se), y = 1/(b.se*b.se), sum = x+y;
            double pooled = (a.beta*x + sign*b.beta*y)/sum;
            // shaPRS 1.21 uses one overlap term in the meta variance.
            double variance = (sum + rho*Math.sqrt(x*y))/(sum*sum);
            double covariance = (1 + rho*Math.sqrt(y/x))/sum;
            double u = 1-weight;
            double beta = u*a.beta + weight*pooled;
            double se = Math.sqrt(u*u/x + weight*weight*variance + 2*u*weight*covariance);
            double size = Math.rint(a.n*u + (a.n+b.n)*weight*(1-rho));
            a.write(meta,pooled,Math.sqrt(variance),tail(pooled/Math.sqrt(variance)),a.n+b.n);
            a.write(blend,beta,se,tail(beta/se),size);
            // Store aligned alleles with the adjunct dosage orientation preserved.
            weights.printRecord(a.id,weight,q,p,a.se,b.se,a.effect,a.other,
                    sign==1?a.effect:a.other,sign==1?a.other:a.effect,rho,adjust);
        }
    }

    private static void fit(List<Pair> rows, Map<String,String> o, String label,
                            VariantScoreAnalysis.TableWriter fits) throws IOException {
        double[] p = new double[rows.size()];
        for (int i=0;i<p.length;i++) p[i]=rows.get(i).p;
        QvalueNative.Estimates est;
        try {
            est = QvalueNative.analyze(p,o,false,true);
        } catch (IOException e) {
            throw new IOException("Local FDR fit failed for "+label+". Check the complete SNP family and pi0. "
                    + e.getMessage(),e);
        }
        int heterogeneous=0;
        for (int i=0;i<p.length;i++) {
            double w = est.lfdr()[i];
            if (!(w>=0 && w<=1)) throw new IOException("Invalid local FDR at "+rows.get(i).a.id);
            rows.get(i).weight=w;
            if (w<1) heterogeneous++;
        }
        fits.printRecord(label,p.length,est.pi0(),heterogeneous);
    }

    private static void select(List<Pair> pairs, Set<String> panel, Map<String,String> opts,
                               Path dir, VariantScoreAnalysis.TableWriter fits) throws IOException {
        var chromosomes = new LinkedHashMap<String,List<Pair>>();
        for (Pair pair : pairs) chromosomes.computeIfAbsent(pair.a.chr,k->new ArrayList<>()).add(pair);
        for (var group : chromosomes.entrySet()) fit(group.getValue(),opts,"chr:"+group.getKey(),fits);
        try (var f = output(dir,"selection.tsv","SNP","chr","lFDR","hapmap3","selected")) {
            for (Pair pair : pairs) {
                boolean member = panel.contains(pair.a.id);
                f.printRecord(pair.a.id,pair.a.chr,pair.weight,member,member || pair.weight<1);
            }
        }
        pairs.removeIf(pair -> pair.weight>=1 && !panel.contains(pair.a.id));
        if (pairs.isEmpty()) throw new IOException("No variants pass the HapMap3 or heterogeneity selection");
    }

    private static String exclusion(Row a, Row b, boolean discard) throws IOException {
        if (b==null) return "proximal-only";
        if (!a.chr.equals(b.chr) || a.pos!=b.pos)
            throw new IOException("Coordinate mismatch at SNP "+a.id+". Check genome builds");
        if (!a.qc.isEmpty()) return "proximal-"+a.qc;
        if (!b.qc.isEmpty()) return "adjunct-"+b.qc;
        if (discard && (a.ambiguous() || b.ambiguous())) return "ambiguous";
        return "";
    }

    private static void analyze(Path dir, Map<String,String> opts, Map<String,Object> m,
                                List<String> warnings, boolean ibd) throws IOException {
        if (ibd) required(opts,"rho");
        double rho = number(opts,"rho",0), adjust = number(opts,"adjust-rho",rho);
        if (Math.abs(rho)>=1 || Math.abs(adjust)>=1) throw new IOException("Require each rho strictly between -1 and 1");
        boolean discard = bool(opts,"discard-ambiguous",true);
        boolean retain = !ibd && bool(opts,"use-proximal-for-missing",true);
        if (!discard) warnings.add("Ambiguous SNPs enabled. Confirm both files use the same strand. Complement matching is off.");
        if (rho!=adjust) warnings.add("Distinct adjustment and blending correlations requested. Check both assumptions.");
        if (opts.containsKey("pi0")) warnings.add("Using a supplied pi0 instead of the default estimated null fraction.");
        var aPath = Path.of(required(opts,"proximal"));
        var bPath = Path.of(required(opts,"adjunct"));
        var aData = read(aPath,ibd);
        var bData = read(bPath,ibd);
        m.put("proximal_sha256",hash(aPath));
        m.put("adjunct_sha256",hash(bPath));
        m.put("rho",rho);
        m.put("adjust_rho",adjust);
        var pairs = new ArrayList<Pair>();
        var fallback = new ArrayList<Row>();
        int unmatched=0;
        try (var audit = output(dir,"audit.tsv","SNP","reason","action","strand_flipped","effect_reversed")) {
            for (Row a : aData.values()) {
                Row b = bData.remove(a.id);
                String reason = exclusion(a,b,discard);
                if (reason.isEmpty()) {
                    int sign = BridgePrsLocusData.orientation(a.effect,a.other,b.effect,b.other,discard);
                    if (sign!=0) {
                        boolean strand = !(sign==1 ? a.effect.equals(b.effect) : a.effect.equals(b.other));
                        pairs.add(new Pair(a,b,sign,adjust));
                        audit.printRecord(a.id,"matched",ibd?"see-selection":"blend",strand,sign<0);
                        continue;
                    }
                    reason="allele-mismatch";
                }
                unmatched++;
                if (retain) fallback.add(a);
                audit.printRecord(a.id,reason,retain?"proximal":"excluded","NA","NA");
            }
            for (Row b : bData.values()) audit.printRecord(b.id,"adjunct-only","excluded","NA","NA");
        }
        if (unmatched>0 || !bData.isEmpty())
            warnings.add(unmatched+" proximal variants "+(retain?"retained unchanged":"excluded")+" and "+
                    bData.size()+" adjunct-only variants excluded. Review audit.tsv before using these estimates.");
        if (pairs.isEmpty()) throw new IOException("No usable matched SNPs. Check variant identifiers, QC and alleles");
        m.put("matched",pairs.size());
        m.put("proximal_fallback",fallback.size());
        try (var fits = output(dir,"fits.tsv","family","variants","pi0","lfdr_below_one")) {
            if (ibd) {
                Path panelPath = Path.of(required(opts,"hapmap3"));
                m.put("hapmap3_sha256",hash(panelPath));
                select(pairs,panel(panelPath),opts,dir,fits);
                warnings.add("R048 selection uses chromosome-specific local FDR and a pooled refit. Check selection.tsv and the supplied overlap.");
            }
            fit(pairs,opts,ibd?"refit":"all",fits);
        }
        m.put("blended",pairs.size());
        try (var weights = output(dir,"weights.tsv","SNP","lFDR","Qval","Phet","SE_A","SE_B",
                    "A1.x","A2.x","A1.y","A2.y","rho","adjust_rho");
             var meta = output(dir,"meta.tsv",HEADER.split(" "));
             var blend = output(dir,"shaprs.tsv",HEADER.split(" "))) {
            for (Pair pair : pairs) pair.write(rho,adjust,weights,meta,blend);
            for (Row row : fallback) {
                row.write(meta,row.beta,row.se,row.p,row.n);
                row.write(blend,row.beta,row.se,row.p,row.n);
            }
        }
    }
}
