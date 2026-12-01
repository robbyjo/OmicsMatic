/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.security.*;
import java.util.*;
import java.util.regex.Pattern;
import jdistlib.ChiSquare;
import static org.jlinalg.cli.NextflowFiles.*;

/** Every emitted variant, original numerical state, rounded tail and complete solver trace. */
final class BoltLmmWorkflowAudit {
    private BoltLmmWorkflowAudit() { }
    private static final List<String> PREFIX=List.of("SNP","CHR","BP","GENPOS","ALLELE1","ALLELE0","A1FREQ");
    private static final List<String> STATS=List.of("CHISQ_LINREG","P_LINREG","BETA","SE","CHISQ_BOLT_LMM_INF","P_BOLT_LMM_INF");
    private static final Pattern NONFINITE=Pattern.compile("(?i)(?<![A-Za-z0-9_])(?:[+-]?nan|[+-]?inf)(?![A-Za-z0-9_])");
    private static final double LOG10=Math.log(10.0);
    record Interval(double low,double high) { }
    static double floating(String token) throws IOException {
        return switch(token.toLowerCase(Locale.ROOT)) {
            case "nan","-nan","+nan"->Double.NaN;case "inf","+inf","infinity","+infinity"->Double.POSITIVE_INFINITY;
            case "-inf","-infinity"->Double.NEGATIVE_INFINITY;default->BoltLmmWorkflowInputs.numeric(token);
        };
    }
    /** Default C++ ostream precision is six significant digits, including suppressed trailing zeroes. */
    static Interval rounded(String token,int significant) throws IOException {
        double value=floating(token);if(!Double.isFinite(value))throw new IOException("Finite rounded BOLT value required");
        if(value==0)return new Interval(0,0);
        BigDecimal exact;
        try {exact=new BigDecimal(token);}catch(NumberFormatException invalid){throw new IOException("Invalid BOLT decimal display",invalid);}
        int order=exact.precision()-exact.scale()-1;
        double half=BigDecimal.valueOf(5).scaleByPowerOfTen(order-significant).doubleValue();
        double guard=8*Math.ulp(value);return new Interval(value-half-guard,value+half+guard);
    }
    static void displayed(String actual,double expected,String field) throws IOException {
        double number=floating(actual);
        if(!Double.isFinite(expected)) {if(!(Double.isNaN(number)&&Double.isNaN(expected)) && number!=expected)throw new IOException("BOLT source IEEE metadata state differs: "+field);return;}
        Interval interval=rounded(actual,6);double guard=1e-12*Math.max(1,Math.abs(expected));
        if(expected<interval.low()-guard || expected>interval.high()+guard)throw new IOException("BOLT complete native input/output metadata differs: "+field+" (source="+actual+", native="+expected+")");
    }
    private static double logDecimal(BigDecimal value) throws IOException {
        if(value.signum()<=0)return Double.NEGATIVE_INFINITY;
        int exponent=value.precision()-value.scale()-1;
        if(Math.abs((long)exponent)>1_000_000)throw new IOException("BOLT displayed probability exceeds native exponent capacity");
        return Math.log(value.scaleByPowerOfTen(-exponent).doubleValue())+exponent*LOG10;
    }
    static void probability(String display,String statistic,String edition) throws IOException {
        double stat=floating(statistic);
        if(stat==-1e9) {if(floating(display)!=1)throw new IOException("BOLT bad-SNP sentinel must retain source P=1");return;}
        if(!Double.isFinite(stat) || stat<0)throw new IOException("Unexpected nonfinite/negative BOLT association statistic; no result admitted");
        Interval statisticRange=rounded(statistic,6);
        double low=Math.max(0,statisticRange.low()),high=Math.max(0,statisticRange.high());
        BigDecimal p;
        try{p=new BigDecimal(display);}catch(NumberFormatException invalid){throw new IOException("Invalid source probability display",invalid);}
        if(p.signum()<0 || p.compareTo(BigDecimal.ONE)>0)throw new IOException("Source probability outside[0,1]");
        if(p.signum()==0) {
            if(!edition.equals("2.1") || ChiSquare.cumulative(high,1,false,false)!=0)
                throw new IOException("BOLT zero tail is outside the original2.1 underflow state");
            return;
        }
        int order=p.precision()-p.scale()-1;
        if(Math.abs((long)order)>1_000_000)throw new IOException("BOLT probability exponent capacity exceeded");
        BigDecimal half=BigDecimal.valueOf(5).scaleByPowerOfTen(order-2);
        double allowedLow=logDecimal(p.subtract(half)),allowedHigh=logDecimal(p.add(half).min(BigDecimal.ONE));
        double pLow=ChiSquare.cumulative(high,1,false,true),pHigh=ChiSquare.cumulative(low,1,false,true);
        boolean ordinary=pLow<=allowedHigh+1e-10 && pHigh>=allowedLow-1e-10;
        if(edition.equals("2.3.4") && ChiSquare.cumulative(high,1,false,false)==0) {
            // Literal original extreme-tail display approximation, separately from true log-SF.
            double first=sourceExtreme(high),last=sourceExtreme(low);
            ordinary|=first<=allowedHigh+1e-10 && last>=allowedLow-1e-10;
        }
        if(!ordinary)throw new IOException("BOLT probability/statistic disagree after source display rounding: "+display+" / "+statistic);
    }
    private static double sourceExtreme(double stat) {return Math.log(2.0)-stat/2-0.5*Math.log(stat*2*Math.PI);}
    static String effectState(String betaToken,String seToken,String statToken,String edition) throws IOException {
        double beta=floating(betaToken),se=floating(seToken),stat=floating(statToken);
        if(stat==-1e9) {
            if(!Double.isNaN(se) || edition.equals("2.3.4") && beta!=0)throw new IOException("BOLT source bad-SNP effect state differs");
            return "source-bad-snp-projected-norm-below0.1";
        }
        if(stat==0 && Double.isNaN(beta) && Double.isNaN(se))return "source-zero-score-undefined-effect";
        if(!Double.isFinite(beta) || !Double.isFinite(se) || se<=0 || !Double.isFinite(stat) || stat<0)
            throw new IOException("Unexpected nonfinite/nonpositive BOLT effect/SE state");
        Interval b=rounded(betaToken,6),s=rounded(seToken,6),chi=rounded(statToken,6);
        double absLow=b.low()<=0 && b.high()>=0?0:Math.min(Math.abs(b.low()),Math.abs(b.high()));
        double absHigh=Math.max(Math.abs(b.low()),Math.abs(b.high()));
        if(s.low()<=0)throw new IOException("BOLT rounded positive SE has no finite positive precision interval");
        double lo=Math.pow(absLow/s.high(),2),hi=Math.pow(absHigh/s.low(),2);
        if(lo>chi.high()*(1+1e-10)+1e-12 || hi<chi.low()*(1-1e-10)-1e-12)
            throw new IOException("BOLT approximate beta/SE and infinitesimal statistic disagree after full source display rounding");
        return "finite-source-effect";
    }
    static Map<String,Object> log(Path folder,String edition,String diagnostics,BoltLmmWorkflowInputs.Snapshot snapshot,int maximumIterations) throws IOException {
        String stdout=utf8(bytes(folder.resolve("worker/stdout.log"),67_108_864));
        String stderr=utf8(bytes(folder.resolve("worker/stderr.log"),67_108_864));String all=stdout+'\n'+stderr;
        if(!BoltLmmWorkflowRuntime.banner(all,edition) || !stdout.contains("Total elapsed time for analysis ="))throw new IOException("Original BOLT edition/final analysis trace is incomplete");
        var warnings=new ArrayList<String>();boolean cgPending=false;int cgGroups=0;int iteration=0;
        for(String line:stdout.split("\n")) {
            if(line.contains("rNorms/orig: (")) {
                var match=Pattern.compile("\\biter ([0-9]+):").matcher(line);
                if(!match.find())throw new IOException("Unknown BOLT CG trace record");int next=Integer.parseInt(match.group(1));
                if(next==1) {if(cgPending)throw new IOException("BOLT CG iteration block ended without convergence; no completed prefix");cgGroups++;}
                cgPending=true;iteration=next;
                if(NONFINITE.matcher(line).find())throw new IOException("BOLT CG trace contains nonfinite numerical state");
            }
            if(line.contains("Converged at iter ") && line.contains("rNorms/orig all < CGtol="))cgPending=false;
            if(line.contains("active reps") && NONFINITE.matcher(line).find())throw new IOException("BOLT VB trace contains nonfinite numerical state");
        }
        if(cgPending || cgGroups==0)throw new IOException("BOLT complete CG solver trace has an unclosed/missing convergence block (last="+iteration+", limit="+maximumIterations+")");
        for(String line:all.split("\n")) {
            String lower=line.toLowerCase(Locale.ROOT);
            if(lower.contains("error:") || lower.contains("may not have converged") || lower.contains("iteration limit reached")
                || lower.contains("heritability estimate is close") || Pattern.compile("(?i)=\\s*[+-]?(?:nan|inf)(?![A-Za-z0-9_])").matcher(line).find())
                throw new IOException("Original BOLT numerical/process trace is unadmitted: "+line);
            if(line.contains("WARNING"))warnings.add(line.strip());
        }
        if(diagnostics.equals("reject-source-warnings") && !warnings.isEmpty())throw new IOException("Original BOLT emitted warnings under reject-source-warnings policy");
        if(!stdout.contains("Total indivs after QC: "+snapshot.genotypeSamples()+"\n")
            || !stdout.contains("Number of indivs with no missing phenotype(s) to use: "+snapshot.phenotypeSamples()+"\n"))
            throw new IOException("Complete original BOLT genotype/phenotype sample counters differ from the native census");
        return Map.of("complete_cg_blocks",cgGroups,"warnings",warnings,"source_numerical_failure",false,
            "unconverged_prefix_admitted",false,"native_used_sample_count",snapshot.usedSamples(),"whole_original_trace_read",true);
    }
    private static final class Ledger implements AutoCloseable {
        final MessageDigest digest;final OutputStream output;long count;
        Ledger(Path file) throws IOException {
            try{digest=MessageDigest.getInstance("SHA-256");}catch(NoSuchAlgorithmException impossible){throw new AssertionError(impossible);}
            output=file==null?OutputStream.nullOutputStream():new BufferedOutputStream(Files.newOutputStream(file,StandardOpenOption.CREATE_NEW));
        }
        void row(Object value) throws IOException {byte[] raw=(NextflowJson.json(value)+"\n").getBytes(StandardCharsets.UTF_8);output.write(raw);digest.update(raw);count=Math.addExact(count,raw.length);}
        Pin pin(){return new Pin(count,HexFormat.of().formatHex(digest.digest()));}
        @Override public void close() throws IOException {output.close();}
    }
    static Map<String,Pin> audit(BoltLmmWorkflowData.Request r,Map<String,Object> job,Path folder,boolean write) throws IOException {
        return audit(r,job,folder,write,BoltLmmWorkflowInputs.census(r,job));
    }
    static Map<String,Pin> audit(BoltLmmWorkflowData.Request r,Map<String,Object> job,Path folder,boolean write,BoltLmmWorkflowInputs.Snapshot snapshot) throws IOException {
        Path nativeFolder=folder.resolve("native");
        var pins=new TreeMap<>(BoltLmmWorkflowInputs.render(snapshot,write?nativeFolder:null));
        int iterations=(int)BoltLmmWorkflowInputs.option(job,"maxIters",500);
        var log=log(folder,r.edition(),r.diagnostics(),snapshot,iterations);
        var counts=new TreeMap<String,Object>();long[] allRows={0},allCells={0},knownStates={0};
        try(var ledger=new Ledger(write?nativeFolder.resolve("variants.jsonl"):null)) {
            for(var entry:snapshot.variants().entrySet()) {
                String type=entry.getKey();Path path=folder.resolve("worker/"+type+".stats");
                var expected=entry.getValue().stream().filter(BoltLmmWorkflowInputs.Variant::included).iterator();
                String[][] columns={null};int[] emitted={0};boolean[] bayes={false};
                var budget=new BoltLmmWorkflowInputs.Budget(r.bounds());
                BoltLmmWorkflowInputs.lines(path,budget,(fields,line)->{
                    if(line==1) {
                        var names=new ArrayList<>(PREFIX);names.add(type.equals("impute") || type.equals("bgen")?"INFO":"F_MISS");names.addAll(STATS);
                        if(fields.length==names.size()+2){names.add("CHISQ_BOLT_LMM");names.add("P_BOLT_LMM");bayes[0]=true;}
                        if(!names.equals(List.of(fields)))throw new IOException("Unexpected original BOLT association columns: "+List.of(fields));
                        String mode=text(job.get("mode"));
                        if(mode.equals("lmmForceNonInf") && !bayes[0] || mode.equals("lmmInfOnly") && bayes[0])throw new IOException("Original BOLT output silently changed the explicitly selected association model");
                        if(mode.equals("lmm") && !bayes[0] && !utf8(bytes(folder.resolve("worker/stdout.log"),67_108_864)).contains("Not computing non-inf assoc stats"))throw new IOException("Default BOLT mixture output absent without its original CV decision");
                        columns[0]=fields;return;
                    }
                    if(fields.length!=columns[0].length || !expected.hasNext())throw new IOException("Extra or malformed original BOLT output row; no prefix admitted");
                    var v=expected.next();
                    if(!fields[0].equals(v.id) || BoltLmmWorkflowInputs.whole(fields[1])!=v.chromosome || BoltLmmWorkflowInputs.whole(fields[2])!=v.position
                        || !fields[4].equals(v.a1) || !fields[5].equals(v.a0))throw new IOException("Complete original BOLT output identity/order/alleles differ from captured genotypes");
                    double geneticPosition=floating(fields[3]);if(!Double.isFinite(geneticPosition) || geneticPosition<0)throw new IOException("Invalid original genetic position");
                    displayed(fields[6],v.freq,"A1FREQ");displayed(fields[7],type.equals("impute") || type.equals("bgen")?v.info:v.missing,"INFO/F_MISS");
                    probability(fields[9],fields[8],r.edition());probability(fields[13],fields[12],r.edition());
                    if(bayes[0])probability(fields[15],fields[14],r.edition());
                    String state=effectState(fields[10],fields[11],fields[12],r.edition());if(!state.equals("finite-source-effect"))knownStates[0]++;
                    ledger.row(Map.of("format",type,"source_input_index",v.index,"original_columns",List.of(columns[0]),"original_values",List.of(fields),
                        "native_a1_frequency",BoltLmmWorkflowInputs.ieee(v.freq),"native_info_or_missing",BoltLmmWorkflowInputs.ieee(type.equals("impute") || type.equals("bgen")?v.info:v.missing),"effect_state",state));
                    emitted[0]++;if(++allRows[0]>r.bounds().outputRows())throw new IOException("Complete BOLT output population exceeds declared row capacity");allCells[0]+=fields.length;
                });
                if(columns[0]==null || expected.hasNext())throw new IOException("Original BOLT output omits declared retained variants; no completed prefix");
                counts.put(type,Map.of("complete_rows",emitted[0],"bayesian_columns",bayes[0]));
            }
            pins.put("variants.jsonl",ledger.pin());
        }
        var summary=new LinkedHashMap<String,Object>();summary.put("status","PASS_COMPLETE_ORIGINAL_BOLT_ASSOCIATION_NATIVE_AUDIT");summary.put("edition",r.edition());summary.put("job",job.get("id"));
        summary.put("original_mode",job.get("mode"));summary.put("tables",counts);summary.put("complete_output_rows",allRows[0]);summary.put("complete_output_cells",allCells[0]);summary.put("known_source_undefined_effect_rows",knownStates[0]);
        summary.put("input_census",snapshot.summary());summary.put("original_trace_audit",log);summary.put("native_recomputes_mixed_model_fit",false);summary.put("author_recipe_reproduced",false);
        byte[] raw=(NextflowJson.json(summary)+"\n").getBytes(StandardCharsets.UTF_8);pins.put("SUMMARY.json",new Pin(raw.length,sha(raw)));
        if(write)Files.write(nativeFolder.resolve("SUMMARY.json"),raw,StandardOpenOption.CREATE_NEW);
        else for(var e:pins.entrySet())if(!pin(nativeFolder.resolve(e.getKey()),r.bounds().memberBytes(),()->{}).equals(e.getValue()))throw new IOException("Recomputed complete BOLT native audit differs: "+e.getKey());
        return pins;
    }
}
