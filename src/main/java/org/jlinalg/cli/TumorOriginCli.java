/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.util.*;
import java.nio.file.Path;
import java.math.BigDecimal;
import jdistlib.Binomial;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** Research-only tumor-origin hypotheses given fixed human copy-state estimates. */
final class TumorOriginCli {
    private TumorOriginCli() {}
    private static final String NA = "NA";
    private static final double ALPHA = 0.01;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("--help")) {
            out.println("""
                tumor-origin assess --input counts.tsv --out NEW
                TSV columns: id, alt_count, depth, purity, total_cn, minor_cn, variant_cn,
                dbsnp_germline, exac_count. Use NA for unknown variant_cn or database flags.
                Research only. Fixed human tumor estimates. No copy-number fitting or clinical use.
                Read hypotheses.tsv, assessments.tsv and WARNINGS.md. Review ambiguous origins.
                SKIP3 restore missing file. FAIL2 check fields and ranges. See docs/literature/tumor-origin.md.""");
            return 0;
        }
        try {
            if (!args[0].equals("assess")) throw new IOException("Choose assess");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),Set.of("input","out"));
            return execute("tumor-origin","assess",opts,out,err,(dir,m,w)->analyze(opts,dir,m,w));
        } catch (Exception ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See tumor-origin --help.");
            return 2;
        }
    }

    // Probability-ordered two-sided exact test. Find the opposite tail by monotonicity either side of the mode.
    static double probability(int k, int n, double p) {
        if (p == 0) return k == 0 ? 1 : 0;
        if (p == 1) return k == n ? 1 : 0;
        int mode = (int)Math.floor((n+1.0)*p);
        double threshold = Binomial.density(k,n,p,true) + Math.log1p(1e-7);
        if (Binomial.density(mode,n,p,true) <= threshold) return 1;
        int lo = k<mode ? mode : -1, hi = k<mode ? n+1 : mode;
        while (hi-lo>1) {
            int middle = lo + (hi-lo)/2;
            boolean tail = Binomial.density(middle,n,p,true) <= threshold;
            if (tail == (k<mode)) hi = middle; else lo = middle;
        }
        double lower = k<mode ? Binomial.cumulative(k,n,p,true,false) :
                lo<0 ? 0 : Binomial.cumulative(lo,n,p,true,false);
        double upper = k>mode ? Binomial.cumulative(k-1,n,p,false,false) :
                hi>n ? 0 : Binomial.cumulative(hi-1,n,p,false,false);
        double value = lower+upper;
        if (!Double.isFinite(value) || value<0) throw new ArithmeticException("Invalid binomial tail");
        // Keep the exact 0.01 boundary on the rejected side despite last-bit tail rounding.
        if (Math.abs(value-ALPHA) <= 8*Math.ulp(ALPHA)) return ALPHA;
        return Math.min(1,value);
    }

    private static int count(CSVRecord row, String key) throws IOException {
        String s = field(row,key);
        if (!s.matches("[0-9]+")) throw new IOException("Expected nonnegative integer " + key + " on row " + row.getRecordNumber());
        return Integer.parseInt(s);
    }

    private record Model(int alt, int depth, BigDecimal purity, int total, int minor, int variant) {
        static Model read(CSVRecord row) throws IOException {
            int depth = count(row,"depth"), k = count(row,"alt_count");
            int total = count(row,"total_cn"), minor = count(row,"minor_cn");
            int v = field(row,"variant_cn").equals(NA) ? -1 : count(row,"variant_cn");
            String raw = field(row,"purity");
            if (raw.length()>64) throw new IOException("Use a decimal purity in [0,1]");
            BigDecimal p = new BigDecimal(raw);
            if (depth<1 || depth>100_000_000 || k>depth || p.signum()<0 || p.compareTo(BigDecimal.ONE)>0 ||
                    p.scale() < -64 || p.scale()>64 || total<1 || minor>total/2 ||
                    (v>=0 && v!=minor && v!=total-minor))
                throw new IOException("Check depth, alternate count, purity and copy states on row " + row.getRecordNumber());
            return new Model(k,depth,p,total,minor,v);
        }

        int[] states() {
            if (variant>=0) return new int[]{variant};
            if (minor == total-minor) return new int[]{minor};
            return new int[]{minor,total-minor};
        }

        boolean belowClonal(int copies) {
            // Compare fractions before division so equality at the published boundary stays strict.
            var denominator = purity.multiply(BigDecimal.valueOf(total-2L)).add(BigDecimal.valueOf(2));
            return denominator.multiply(BigDecimal.valueOf(3L*alt))
                    .compareTo(purity.multiply(BigDecimal.valueOf(2L*depth)).multiply(BigDecimal.valueOf(copies)))<0;
        }
    }

    private record Prediction(String origin, String reason, double somatic, double germline) {}

    private static Prediction predict(String id, Model model, TableWriter details) throws IOException {
        int[] candidates = model.states();
        double p = model.purity.doubleValue(), normal = BigDecimal.ONE.subtract(model.purity).doubleValue();
        double denominator = p*model.total+2*normal;
        double bestS = 0, bestG = 0;
        int smallest = Integer.MAX_VALUE;
        for (int v : candidates) {
            double s = (p*v)/denominator, g = (p*v+normal)/denominator;
            double ps = probability(model.alt,model.depth,s), pg = probability(model.alt,model.depth,g);
            details.printRecord(id,v,s,g,ps,pg);
            bestS = Math.max(bestS,ps);
            bestG = Math.max(bestG,pg);
            if (v>0) smallest = Math.min(smallest,v);
        }
        String origin = "ambiguous", reason;
        if (model.alt==0) reason="no_alternate_observations";
        else if (p==0) reason="no_tumor";
        else if (p==1) reason="no_normal_component";
        else if (bestS>ALPHA && bestG>ALPHA) reason="both_compatible";
        else if (bestS>ALPHA) { origin="somatic"; reason="only_somatic"; }
        else if (bestG>ALPHA) { origin="germline"; reason="only_germline"; }
        else if (model.purity.compareTo(new BigDecimal("0.2"))>0 &&
                smallest!=Integer.MAX_VALUE && model.belowClonal(smallest)) {
            origin="subclonal_somatic";
            reason="below_clonal_expectation";
        } else reason="neither_compatible";
        return new Prediction(origin,reason,bestS,bestG);
    }

    private static void analyze(Map<String,String> opts, Path dir, Map<String,Object> meta, List<String> warnings) throws IOException {
        var source = input(opts,"input");
        var ids = new HashSet<String>();
        Map<String,Integer> totals = new LinkedHashMap<>();
        int ambiguous=0, multiple=0, unknown=0, extreme=0, underflow=0;
        try (var rows=open(source.path(),"id","alt_count","depth","purity","total_cn","minor_cn","variant_cn","dbsnp_germline","exac_count");
             var detail=output(dir,"hypotheses.tsv","id","variant_cn","expected_somatic","expected_germline","p_somatic","p_germline");
             var calls=output(dir,"assessments.tsv","id","observed_af","states","max_p_somatic","max_p_germline",
                     "origin","reason","dbsnp_germline","exac_count","decision","exclusions")) {
            for (var row : rows) {
                String id=field(row,"id");
                if (id.equals(NA) || !id.equals(id.strip()) || id.chars().anyMatch(Character::isISOControl) || !ids.add(id))
                    throw new IOException("Check unique nonmissing id on row " + row.getRecordNumber());
                Model model=Model.read(row);
                String db=field(row,"dbsnp_germline"), ex=field(row,"exac_count");
                if (!Set.of("0","1",NA).contains(db)) throw new IOException("Use 0, 1 or NA for dbsnp_germline");
                boolean incomplete=db.equals(NA) || ex.equals(NA);
                boolean frequent=!ex.equals(NA) && count(row,"exac_count")>2;
                Prediction result=predict(id,model,detail);
                if (model.states().length>1) multiple++;
                if (result.somatic==0 || result.germline==0) underflow++;
                if (result.origin.equals("ambiguous")) ambiguous++;
                if (incomplete) unknown++;
                double purity=model.purity.doubleValue();
                if (purity<=0.2 || purity>=0.9) extreme++;
                List<String> reasons=new ArrayList<>();
                if (result.origin.equals("germline")) reasons.add("predicted_germline");
                if (db.equals("1")) reasons.add("known_dbsnp_germline");
                if (frequent) reasons.add("exac_gt_2");
                String decision=!reasons.isEmpty() ? "exclude" :
                        incomplete || result.origin.equals("ambiguous") ? "review" : "retain";
                totals.merge(decision,1,Integer::sum);
                calls.printRecord(id,(double)model.alt/model.depth,model.states().length,result.somatic,result.germline,
                        result.origin,result.reason,db,ex,decision,reasons.isEmpty() ? NA : String.join(",",reasons));
            }
        }
        if (ids.isEmpty()) throw new IOException("Supply at least one count record");
        source.check();
        meta.put("input_sha256",source.sha256());
        meta.put("alpha",ALPHA);
        meta.put("records",ids.size());
        meta.put("multiple_states",multiple);
        for (String key : List.of("retain","exclude","review")) meta.put(key,totals.getOrDefault(key,0));
        warnings.add("Research only. Tumor-only estimates cannot establish inherited status or guide patient care. Verify purity and copy-state inputs. No copy-number fitting or pathogenicity classification was performed.");
        if (multiple>0) warnings.add(multiple+" rows lack a selected variant copy count. Check both hypotheses. Compatibility at either copy state is a sensitivity analysis.");
        if (ambiguous>0 || unknown>0) warnings.add(ambiguous+" ambiguous origins and "+unknown+" incomplete database annotations. Review unresolved rows. An independent exclusion still takes precedence.");
        if (extreme>0) warnings.add(extreme+" rows have purity at or below 20% or at least 90%. Check whether admixture permits reliable discrimination.");
        if (underflow>0) warnings.add(underflow+" rows have a zero test probability from an impossible outcome or numerical underflow.");
    }
}
