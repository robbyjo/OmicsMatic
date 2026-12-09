/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.GwasHarmoniserReference.*;
import static org.jlinalg.cli.GwasHarmoniserPolicy.*;

/** Streams one cohort; stores only reference decisions on disk between counting and output. */
final class GwasHarmoniserTable {
    private final Path data;
    private final GwasHarmoniserReference ref;
    private final GwasHarmoniserPolicy policy;
    private final List<String> columns;
    private final Map<String,Integer> index;
    private long zeroEaf,partialCi,clamped;

    GwasHarmoniserTable(Path data,GwasHarmoniserReference ref,GwasHarmoniserPolicy policy) throws IOException {
        this.data=data;
        this.ref=ref;
        this.policy=policy;
        try (var in=FollowupSupport.textReader(data)) {
            String line=in.readLine();
            if (line==null) throw new VariantScoreAnalysis.Unavailable("Empty summary-statistics input");
            columns=List.of(line.replaceFirst("^\\uFEFF","").split("\\t",-1));
        }
        index=new HashMap<>();
        for (int i=0;i<columns.size();i++) {
            String key=columns.get(i);
            if (key.isBlank() || index.put(key,i)!=null) throw new IOException("Blank or duplicate summary-statistics column: "+key);
        }
        for (String name:List.of("chromosome","base_pair_location","effect_allele","other_allele"))
            if (!index.containsKey(name)) throw new IOException("Missing required tab-separated GWAS-SSF column "+name);
        if (policy.mode.equals("infer") && !index.containsKey("effect_allele_frequency"))
            throw new IOException("Frequency inference requires an effect_allele_frequency column");
    }
    private String get(String[] row,String key) {
        Integer idx=index.get(key);
        return idx==null ? NA : clean(row[idx]);
    }
    private interface Visitor { void accept(long n,String[] row) throws IOException; }
    private long visit(Visitor visitor) throws IOException {
        try (var in=FollowupSupport.textReader(data)) {
            in.readLine();
            long n=0;
            for (String line; (line=in.readLine())!=null;) {
                String[] row=line.split("\\t",-1);
                if (row.length!=columns.size()) throw new IOException("Unexpected field count at summary row "+(n+1));
                visitor.accept(++n,row);
            }
            return n;
        }
    }

    private static final class Sample {
        long remaining, quota;
        boolean take(SplittableRandom rng) {
            boolean keep=rng.nextLong(remaining--)<quota;
            if (keep) quota--;
            return keep;
        }
    }
    private Map<String,Sample> samplingPlan() throws IOException {
        var groups=new HashMap<String,Sample>();
        if (policy.method.equals("two-stage")) {
            visit((n,row)->groups.computeIfAbsent(get(row,"chromosome"),k->new Sample()).remaining++);
            for (Sample s:groups.values()) {
                long tenth=(s.remaining+1)/10; // GNU wc -l includes the header.
                s.quota=tenth>100 ? tenth : s.remaining;
            }
        }
        return groups;
    }
    void run(Path dir,boolean harmonise,Map<String,Object> manifest,List<String> warnings) throws IOException {
        Counts all=new Counts(),screen=new Counts();
        var plan=samplingPlan();
        var rng=new SplittableRandom(policy.seed);
        Path cache=dir.resolve("reference-matches.tmp");
        long total;
        try (var out=Files.newBufferedWriter(cache)) {
            total=visit((n,row)->{
                String chrom=get(row,"chromosome"), ea=get(row,"effect_allele").toUpperCase(Locale.ROOT), oa=get(row,"other_allele").toUpperCase(Locale.ROOT);
                Match m=ref.match(chrom,get(row,"base_pair_location"),get(row,"rsid"),ea,oa);
                all.add(m.strand());
                if (!plan.isEmpty() && plan.get(chrom).take(rng)) screen.add(m.strand());
                Variant v=m.variant();
                String[] fields=v==null ? new String[]{m.strand(),Integer.toString(m.code())} :
                    new String[]{m.strand(),"0",v.chrom(),Integer.toString(v.pos()),v.id(),v.ref(),v.alt(),v.af()};
                out.write(String.join("\t",fields)); out.newLine();
            });
        }
        if (total==0) throw new VariantScoreAnalysis.Unavailable("No summary-statistics records");
        String sampled=plan.isEmpty() ? "not-used" : screen.screenMode(policy.threshold);
        String consensus=plan.isEmpty() || sampled.equals("rerun") ? all.fullMode(policy.threshold) : sampled;
        String mode=policy.mode.equals("consensus") ? consensus : policy.mode;
        try (var counts=VariantScoreAnalysis.output(dir,"counts.tsv","metric","value")) {
            counts.printRecord("Forward strand variant",all.forward);
            counts.printRecord("Reverse strand variant",all.reverse);
            counts.printRecord("Palindromic variant",all.palindromic);
            counts.printRecord("No VCF record found",all.unmatched);
            counts.printRecord("Invalid variant for harmonisation",all.invalid);
            counts.printRecord("Full_ratio",all.informative()>0 ? Double.toString(all.forwardRate()) : NA);
            if (!plan.isEmpty()) {
                counts.printRecord("10_percent_forward",screen.forward);
                counts.printRecord("10_percent_reverse",screen.reverse);
                counts.printRecord("10_percent_ratio",screen.informative()>0 ? Double.toString(screen.forwardRate()) : NA);
                counts.printRecord("screen_decision",sampled);
            }
            counts.printRecord("palin_mode",consensus);
            counts.printRecord("applied_palin_mode",mode);
        }
        long admitted=writeRows(dir,cache,mode,harmonise);
        Files.delete(cache);
        manifest.put("release","v1.1.12"); manifest.put("source_commit","9151eef7e99cba7b30393ba98a2b0781979e3876");
        manifest.put("consensus_method",policy.method); manifest.put("threshold",policy.threshold);
        if (!plan.isEmpty()) manifest.put("sampling_seed",policy.seed);
        manifest.put("input_rows",total); manifest.put("informative_rows",all.informative());
        manifest.put("admitted_rows",admitted); manifest.put("consensus",consensus); manifest.put("applied_palin_mode",mode);
        if (mode.equals("infer")) { manifest.put("af_field",policy.afField); manifest.put("infer_maf_threshold",policy.maf); }
        if (all.informative()==0) warnings.add("No nonpalindromic reference matches. Verify the assembly, contig names and input alleles before using this run.");
        if (admitted<total) warnings.add((total-admitted)+" unresolved rows. Inspect decisions.tsv and hm_code before pooling results; check the reference build and allele evidence.");
        if (zeroEaf>0) warnings.add("The source retains a zero effect-allele frequency on "+zeroEaf+" swapped rows. Review these rows before frequency filtering.");
        if (partialCi>0) warnings.add("Only one odds-ratio confidence bound was available on "+partialCi+" swapped rows. The source leaves it unchanged; recover both bounds before using the interval.");
        if (clamped>0) warnings.add("Source safe_float replaces zero effect fields with the smallest positive normal double and positive infinity with the largest finite double. Verify "+clamped+" affected field values against the submitted data.");
        if (harmonise && index.containsKey("hazard_ratio")) warnings.add("hazard_ratio is an additional source column and is copied without reciprocal transformation. Check the submitted orientation before using it.");
    }

    private long writeRows(Path dir,Path cache,String mode,boolean harmonise) throws IOException {
        List<String> output=new ArrayList<>(columns);
        if (output.remove("neg_log_10_p_value") && !output.contains("p_value")) output.add("p_value");
        for (String s:List.of("hm_code","variant_id","rsid")) if (!output.contains(s)) output.add(s);
        long[] admitted={0};
        try (var staged=Files.newBufferedReader(cache);
             var decisions=VariantScoreAnalysis.output(dir,"decisions.tsv","source_row","chromosome","base_pair_location",
                     "variant_id","rsid","effect_allele","other_allele","strand","hm_code","harmonised","swapped","reference_variant_id","reference_rsid");
             var values=harmonise ? Files.newBufferedWriter(dir.resolve("harmonised.tsv")) : null) {
            if (values!=null) { values.write(String.join("\t",output)); values.newLine(); }
            visit((n,row)->{
                String line=staged.readLine();
                if (line==null) throw new IOException("Summary-statistics input changed between passes");
                String[] f=line.split("\\t",-1);
                Variant v=f.length==2 ? null : new Variant(f[2],Integer.parseInt(f[3]),f[4],f[5],f[6],f[7]);
                Match match=new Match(f[0],Integer.parseInt(f[1]),v);
                String ea=get(row,"effect_allele");
                Double eaf=(harmonise || mode.equals("infer")) ? frequency(get(row,"effect_allele_frequency"),"effect_allele_frequency") : null;
                Outcome decision=policy.decide(match,ea.toUpperCase(Locale.ROOT),eaf,mode);
                if (decision.accepted()) admitted[0]++;
                decisions.printRecord(n,get(row,"chromosome"),get(row,"base_pair_location"),get(row,"variant_id"),get(row,"rsid"),
                        ea,get(row,"other_allele"),match.strand(),decision.code(),decision.accepted(),decision.swapped(),
                        v==null ? NA : v.variantId(),v==null ? NA : v.id());
                if (values!=null) {
                    Map<String,String> result=transform(row,v,decision,eaf);
                    String[] fields=new String[output.size()];
                    for (int i=0;i<fields.length;i++) fields[i]=result.getOrDefault(output.get(i),get(row,output.get(i)));
                    values.write(String.join("\t",fields)); values.newLine();
                }
            });
            if (staged.readLine()!=null) throw new IOException("Summary-statistics input changed between passes");
        }
        return admitted[0];
    }

    private Double effect(String[] row,String field) throws IOException {
        String token=get(row,field);
        Double v=number(token,field);
        if (v!=null && (v==0 || v==Double.POSITIVE_INFINITY)) clamped++;
        return effectNumber(token,field);
    }
    private Map<String,String> transform(String[] row,Variant v,Outcome d,Double eaf) throws IOException {
        Map<String,String> result=new HashMap<>();
        boolean keep=d.accepted(), swap=d.swapped();
        result.put("hm_code",Integer.toString(d.code()));
        result.put("chromosome",keep ? v.chrom() : NA);
        result.put("base_pair_location",keep ? Integer.toString(v.pos()) : NA);
        result.put("effect_allele",keep ? v.alt() : NA);
        result.put("other_allele",keep ? v.ref() : NA);
        result.put("rsid",keep ? v.id() : NA);
        // The original output preserves a submitted variant_id as a passthrough field.
        result.put("variant_id",index.containsKey("variant_id") ? get(row,"variant_id") : keep ? v.variantId() : NA);
        for (String name:List.of("beta","z_score","odds_ratio")) {
            if (!index.containsKey(name)) continue;
            Double x=effect(row,name);
            if (x!=null && swap) x=name.equals("odds_ratio") ? 1/x : -x;
            result.put(name,keep ? numeric(x) : NA);
        }
        Double lower=effect(row,"ci_lower"), upper=effect(row,"ci_upper");
        if (swap && lower!=null && upper!=null) {
            double nextLower=1/upper;
            upper=1/lower; lower=nextLower;
        } else if (swap && (lower!=null || upper!=null)) partialCi++;
        result.put("ci_lower",keep ? numeric(lower) : NA);
        result.put("ci_upper",keep ? numeric(upper) : NA);
        if (swap && eaf!=null) {
            if (eaf==0) zeroEaf++;
            else eaf=1-eaf;
        }
        result.put("effect_allele_frequency",keep ? numeric(eaf) : NA);
        if (index.containsKey("neg_log_10_p_value")) {
            Double lp=number(get(row,"neg_log_10_p_value"),"neg_log_10_p_value");
            result.put("p_value",lp==null ? NA : Double.toString(Math.pow(10,-lp)));
        }
        return result;
    }
}
