/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import java.util.function.UnaryOperator;
import static org.jlinalg.cli.NextflowFiles.*;

/** Typed quantitative-association requests, complete immutable capture and literal upstream argv. */
final class BoltLmmWorkflowData {
    private BoltLmmWorkflowData() { }
    static final String OPERATION = "BOLT_LMM_QUANTITATIVE_ASSOCIATION";
    static final class Unavailable extends IOException {
        private static final long serialVersionUID = 1L;
        Unavailable(String message) { super(message); }
        Unavailable(String message, Throwable cause) { super(message, cause); }
    }
    record Bounds(long inputBytes, long decodedBytes, long inputRows, int samples, int variants,
                  int jobs, int lineBytes, long outputRows, long outputBytes, long memberBytes,
                  int files, int timeout) {
        Map<String,Object> process() { return Map.of("limits", Map.of("maximum_member_bytes",memberBytes,
            "maximum_output_bytes",outputBytes,"maximum_files",files,"timeout_seconds",timeout)); }
    }
    record Request(String edition, Path runtime, List<Map<String,Object>> jobs, String diagnostics,
                   Bounds bounds, Path base, Map<String,Object> raw) { }
    private static final Set<String> PATH_FIELDS = Set.of("fam","bim","bed","file","sample_ids","sample","genetic_map");
    private static final Set<String> PATH_ARRAYS = Set.of("participants","variants","model_snps","files");
    static final Map<String,double[]> NUMERIC = Map.ofEntries(
        Map.entry("maxMissingPerSnp",new double[]{0,1}),Map.entry("maxMissingPerIndiv",new double[]{0,1}),
        Map.entry("h2gGuess",new double[]{Double.MIN_NORMAL,Math.nextDown(1.0)}),
        Map.entry("pEst",new double[]{Double.MIN_NORMAL,Math.nextDown(1.0)}),
        Map.entry("varFrac2Est",new double[]{0,Math.nextDown(1.0)}),
        Map.entry("CGtol",new double[]{Double.MIN_NORMAL,1}),Map.entry("approxLLtol",new double[]{Double.MIN_NORMAL,1e6}),
        Map.entry("genWindow",new double[]{0,10}));
    static final Map<String,long[]> INTEGERS = Map.ofEntries(
        Map.entry("maxModelSnps",new long[]{1,Integer.MAX_VALUE}),Map.entry("covarMaxLevels",new long[]{1,1_000_000}),
        Map.entry("numCalibSnps",new long[]{1,1_000_000}),Map.entry("h2EstMCtrials",new long[]{0,1_000_000}),
        Map.entry("reEstMCtrials",new long[]{0,1_000_000}),Map.entry("CVfoldsSplit",new long[]{2,1000}),
        Map.entry("CVfoldsCompute",new long[]{0,1000}),Map.entry("maxIters",new long[]{1,10_000_000}),
        Map.entry("physWindow",new long[]{0,Integer.MAX_VALUE}),Map.entry("snpsPerBlock",new long[]{1,65536}),
        Map.entry("numLeaveOutChunks",new long[]{1,100000}));
    static final Set<String> BOOLEANS = Set.of("CVnoEarlyExit","noMapCheck");
    static Map<String,Object> map(Object value) throws IOException {
        var result = new LinkedHashMap<String,Object>();
        for (var entry : object(value).entrySet()) result.put(text(entry.getKey()),entry.getValue());
        return result;
    }
    static boolean bool(Object value) throws IOException {
        if (!(value instanceof Boolean flag)) throw new IOException("Explicit BOLT-LMM boolean required");
        return flag;
    }
    static double number(Object value) throws IOException {
        try { double d = Double.parseDouble(token(value)); if (Double.isFinite(d)) return d; }
        catch (NumberFormatException ignored) { /* Uniform invalid-number diagnostic below. */ }
        throw new IOException("Finite BOLT-LMM number required");
    }
    static String token(Object value) throws IOException {
        if (value instanceof NextflowParameters.NumberToken n) return n.text();
        if (value instanceof Number n) return n.toString();
        throw new IOException("Numeric BOLT-LMM option required");
    }
    static String atom(Object value) throws IOException {
        String s = text(value);
        if (s.isEmpty() || s.length()>4096 || s.chars().anyMatch(c -> c<=32 || c>=127)
            || s.indexOf('{')>=0 || s.indexOf('}')>=0)
            throw new Unavailable("Require literal printable ASCII BOLT-LMM tokens; range expansion and rewriting are not implicit");
        return s;
    }
    static Path path(Object value, Path base) throws IOException {
        String s = text(value);
        if (base != null) {
            member(s);
            if (!s.startsWith("inputs/") && !s.equals("runtime-binding.json")) throw new IOException("Captured BOLT input escaped its namespace");
            return base.resolve(s);
        }
        Path p = Path.of(s);
        if (!p.isAbsolute() || !p.normalize().equals(p)) throw new IOException("Explicit normalized absolute BOLT paths required");
        return p;
    }
    static Path file(Map<?,?> value, String key, Request r) throws IOException { return path(value.get(key),r.base()); }
    static List<String> atoms(Object value) throws IOException {
        var result = new ArrayList<String>(); for (Object item:list(value)) result.add(atom(item));
        if (new HashSet<>(result).size()!=result.size()) throw new IOException("Duplicate BOLT option/column token");
        return List.copyOf(result);
    }
    static Request request(Path file, Path base) throws IOException { return request(map(json(file,8_388_608)),base); }
    static Request request(Map<String,Object> raw, Path base) throws IOException {
        keys(raw,"schema_version","operation","edition","runtime","jobs","diagnostic_policy","capacities");
        integer(raw.get("schema_version"),1,1); String edition=text(raw.get("edition"));
        if (!OPERATION.equals(raw.get("operation")) || !Set.of("2.1","2.3.4").contains(edition))
            throw new Unavailable("Unsupported BOLT operation/edition; select an explicit quantitative association edition, without REML/logistic/PLINK fallback");
        var c=object(raw.get("capacities"));
        keys(c,"maximum_input_bytes","maximum_decoded_bytes","maximum_input_rows","maximum_samples","maximum_variants",
            "maximum_jobs","maximum_line_bytes","maximum_output_rows","maximum_output_bytes","maximum_member_bytes","maximum_files","timeout_seconds");
        var b=new Bounds(integer(c.get("maximum_input_bytes"),1,Long.MAX_VALUE/4),integer(c.get("maximum_decoded_bytes"),1,Long.MAX_VALUE/4),
            integer(c.get("maximum_input_rows"),1,Long.MAX_VALUE/4),(int)integer(c.get("maximum_samples"),2,10_000_000),
            (int)integer(c.get("maximum_variants"),1,100_000_000),(int)integer(c.get("maximum_jobs"),1,1_000_000),
            (int)integer(c.get("maximum_line_bytes"),1,268_435_456),integer(c.get("maximum_output_rows"),1,Long.MAX_VALUE/4),
            integer(c.get("maximum_output_bytes"),1,Long.MAX_VALUE/4),integer(c.get("maximum_member_bytes"),1,Long.MAX_VALUE/4),
            (int)integer(c.get("maximum_files"),1,1_000_000),(int)integer(c.get("timeout_seconds"),1,604800));
        String diagnostic=atom(raw.get("diagnostic_policy"));
        if (!Set.of("retain-source-warnings","reject-source-warnings").contains(diagnostic)) throw new IOException("Choose an explicit source-warning policy");
        var jobs=new ArrayList<Map<String,Object>>(); var ids=new HashSet<String>();
        for (Object entry:list(raw.get("jobs"))) {
            var j=map(entry); keys(j,"id","mode","genotype","phenotype","covariates","exclusions","calibration","genetic_map","dosages","impute2","bgen","num_threads","options");
            String id=atom(j.get("id")); if (!id.matches("[A-Za-z0-9][A-Za-z0-9_.-]{0,127}") || !ids.add(id)) throw new IOException("Unique safe BOLT job id required");
            if (!Set.of("lmm","lmmInfOnly","lmmForceNonInf").contains(text(j.get("mode")))) throw new Unavailable("Choose an explicit original infinitesimal/default/forced-mixture association mode");
            integer(j.get("num_threads"),1,1024);
            var g=object(j.get("genotype")); keys(g,"fam","chromosomes"); path(g.get("fam"),base);
            if (list(g.get("chromosomes")).isEmpty()) throw new IOException("Complete nonempty PLINK input required");
            for (Object pair:list(g.get("chromosomes"))) { var p=object(pair); keys(p,"bim","bed"); path(p.get("bim"),base); path(p.get("bed"),base); }
            var p=object(j.get("phenotype")); keys(p,"file","column"); path(p.get("file"),base); atom(p.get("column"));
            var cov=object(j.get("covariates")); keys(cov,"file","categorical","quantitative","missing_indicators");
            var categorical=atoms(cov.get("categorical")); var quantitative=atoms(cov.get("quantitative")); bool(cov.get("missing_indicators"));
            if (!Collections.disjoint(categorical,quantitative)) throw new IOException("A BOLT covariate cannot have two declared types");
            if (cov.get("file")==null) {
                if (!categorical.isEmpty() || !quantitative.isEmpty() || bool(cov.get("missing_indicators"))) throw new IOException("Covariate options require their explicit file");
            } else { path(cov.get("file"),base); if (categorical.isEmpty() && quantitative.isEmpty()) throw new IOException("Covariate file requires selected columns"); }
            var ex=object(j.get("exclusions")); keys(ex,"participants","variants","model_snps");
            for (String key:List.of("participants","variants","model_snps")) for (Object f:list(ex.get(key))) path(f,base);
            var cal=object(j.get("calibration")); keys(cal,"kind","file","column","match_bp"); atom(cal.get("column")); bool(cal.get("match_bp"));
            String kind=text(cal.get("kind")); if (!Set.of("none","chip","reference").contains(kind)) throw new Unavailable("Unsupported BOLT calibration source");
            if (kind.equals("reference")) path(cal.get("file"),base);
            else if (cal.get("file")!=null || bool(cal.get("match_bp"))) throw new IOException("Reference LD options require an explicit reference file");
            if (!text(j.get("mode")).equals("lmmInfOnly") && kind.equals("none")) throw new IOException("Bayesian BOLT association requires explicit chip/reference LD calibration");
            if (edition.equals("2.1") && bool(cal.get("match_bp"))) throw new Unavailable("Original2.1 has no LDscoresMatchBp option; no edition substitution");
            if (j.get("genetic_map")!=null) path(j.get("genetic_map"),base);
            var dosage=object(j.get("dosages")); keys(dosage,"sample_ids","files");
            imputed(dosage,base,false);
            var impute=object(j.get("impute2")); keys(impute,"sample_ids","files","minimum_maf"); imputed(impute,base,true); range(impute.get("minimum_maf"),0,0.5);
            var bgen=object(j.get("bgen")); keys(bgen,"files","minimum_maf","minimum_info"); range(bgen.get("minimum_maf"),0,0.5); range(bgen.get("minimum_info"),0,1);
            for (Object f:list(bgen.get("files"))) { var pair=object(f); keys(pair,"file","sample"); path(pair.get("file"),base); path(pair.get("sample"),base); }
            if (edition.equals("2.1") && !list(bgen.get("files")).isEmpty()) throw new Unavailable("Original BOLT2.1 does not support BGEN; choose its actual dosage/IMPUTE2 inputs or a separately selected2.3.4 analysis");
            var options=object(j.get("options"));
            for (var option:options.entrySet()) {
                String name=text(option.getKey());
                if (NUMERIC.containsKey(name)) range(option.getValue(),NUMERIC.get(name)[0],NUMERIC.get(name)[1]);
                else if (INTEGERS.containsKey(name)) integer(option.getValue(),INTEGERS.get(name)[0],INTEGERS.get(name)[1]);
                else if (BOOLEANS.contains(name)) bool(option.getValue());
                else throw new Unavailable("Unsupported original BOLT parameter: "+name+"; no ignored or substituted option");
            }
            jobs.add(Collections.unmodifiableMap(j));
        }
        if (jobs.isEmpty() || jobs.size()>b.jobs()) throw new IOException("Complete declared BOLT job population exceeds capacity or is empty; no prefix admitted");
        return new Request(edition,path(raw.get("runtime"),base),List.copyOf(jobs),diagnostic,b,base,Collections.unmodifiableMap(raw));
    }
    private static void range(Object value,double low,double high) throws IOException { double n=number(value); if(n<low || n>high) throw new IOException("BOLT numeric option is outside its declared range"); }
    private static void imputed(Map<?,?> m,Path base,boolean impute) throws IOException {
        var files=list(m.get("files"));
        if (files.isEmpty()) { if (m.get("sample_ids")!=null) throw new IOException("Unused imputed sample file"); return; }
        path(m.get("sample_ids"),base);
        for (Object f:files) {
            if (impute) { var pair=object(f); keys(pair,"chromosome","file"); integer(pair.get("chromosome"),1,23); path(pair.get("file"),base); }
            else path(f,base);
        }
    }
    private static Object transform(Object value,String key,UnaryOperator<String> change) throws IOException {
        if (value==null) return null;
        if (value instanceof Map<?,?> m) { var ordered=new TreeMap<String,Object>();for(var e:m.entrySet())ordered.put(text(e.getKey()),e.getValue());var result=new LinkedHashMap<String,Object>();for(var e:ordered.entrySet())result.put(e.getKey(),transform(e.getValue(),e.getKey(),change));return result; }
        if (value instanceof List<?> list) { var result=new ArrayList<Object>(); for(Object item:list) result.add(transform(item,key,change)); return result; }
        if (value instanceof String s && (PATH_FIELDS.contains(key) || PATH_ARRAYS.contains(key))) return change.apply(s);
        return value;
    }
    private static final class CaptureFailure extends RuntimeException {
        private static final long serialVersionUID=1L;
        CaptureFailure(IOException cause) { super(cause); }
    }
    static void copy(Path source,Path target,long maximum) throws IOException {
        if (!Files.isRegularFile(source,LinkOption.NOFOLLOW_LINKS)) throw new Unavailable("Required BOLT input/runtime metadata is missing or forbidden: "+source);
        Pin before=pin(source,maximum,()->{}); Files.copy(source,target);
        if (!before.equals(pin(source,maximum,()->{})) || !before.equals(pin(target,maximum,()->{}))) throw new IOException("BOLT input changed during full immutable capture");
    }
    static Request capture(Request r,Path root) throws IOException {
        Files.createDirectory(root.resolve("inputs")); var originals=new LinkedHashMap<Path,Pin>(); var names=new LinkedHashMap<Path,String>(); long[] total={0};
        var raw=new LinkedHashMap<String,Object>(r.raw()); var jobs=new ArrayList<Object>();
        try {
            for (var job:r.jobs()) jobs.add(transform(job,"",s -> {
                try {
                    Path p=path(s,r.base());
                    if (names.containsKey(p)) return names.get(p);
                    if (!Files.isRegularFile(p,LinkOption.NOFOLLOW_LINKS)) throw new Unavailable("Required BOLT input is missing or forbidden: "+p);
                    Pin before=pin(p,r.bounds().memberBytes(),()->{}); total[0]=Math.addExact(total[0],before.bytes());
                    if (total[0]>r.bounds().inputBytes() || names.size()>=r.bounds().files()) throw new IOException("Complete BOLT input bytes/files exceed capacity");
                    String name="inputs/input-"+names.size()+(s.endsWith(".gz")?".gz":".data");
                    copy(p,root.resolve(name),r.bounds().memberBytes()); originals.put(p,before); names.put(p,name); return name;
                } catch(IOException error) { throw new CaptureFailure(error); }
            }));
        } catch(CaptureFailure error) { throw (IOException)error.getCause(); }
        for (var e:originals.entrySet()) if (!e.getValue().equals(pin(e.getKey(),r.bounds().memberBytes(),()->{}))) throw new IOException("Complete original BOLT input set changed during capture");
        copy(r.runtime(),root.resolve("runtime-binding.json"),8_388_608); raw.put("runtime","runtime-binding.json"); raw.put("jobs",jobs);
        writeJson(root.resolve("captured-request.json"),raw);
        var sources=new LinkedHashMap<String,Object>(); for(var e:originals.entrySet()) sources.put(e.getKey().toString(),Map.of("captured",names.get(e.getKey()),"identity",e.getValue()));
        writeJson(root.resolve("INPUT-CAPTURE.json"),Map.of("sources",sources,"unique_input_bytes",total[0],"complete_jobs",jobs.size()));
        return request(raw,root);
    }
    static Map<String,Object> replay(Request saved,Path binding) throws IOException {
        var raw=new LinkedHashMap<String,Object>(saved.raw()); var jobs=new ArrayList<Object>();
        for(var j:saved.jobs()) jobs.add(transform(j,"",s -> saved.base().resolve(s).toString()));
        raw.put("jobs",jobs); raw.put("runtime",binding.toString()); return raw;
    }
    static String relative(Path worker,Path file) { return worker.relativize(file).toString().replace('\\','/'); }
    static List<String> arguments(Request r,Map<String,Object> j,Path worker,Path executable) throws IOException {
        var out=new ArrayList<String>(); out.add(executable.toString());
        var g=object(j.get("genotype")); out.add("--fam="+relative(worker,file(g,"fam",r)));
        for (Object value:list(g.get("chromosomes"))) { var pair=object(value); for(String type:List.of("bim","bed")) out.add("--"+type+"="+relative(worker,file(pair,type,r))); }
        var p=object(j.get("phenotype")); out.add("--phenoFile="+relative(worker,file(p,"file",r))); out.add("--phenoCol="+atom(p.get("column")));
        out.add("--"+text(j.get("mode"))); out.add("--numThreads="+integer(j.get("num_threads"),1,1024)); out.add("--verboseStats"); out.add("--statsFile=bed.stats");
        var cov=object(j.get("covariates"));
        if (cov.get("file")!=null) { out.add("--covarFile="+relative(worker,file(cov,"file",r)));
            for(Object column:list(cov.get("categorical"))) out.add("--covarCol="+atom(column));
            for(Object column:list(cov.get("quantitative"))) out.add("--qCovarCol="+atom(column));
            if(bool(cov.get("missing_indicators"))) out.add("--covarUseMissingIndic"); }
        var ex=object(j.get("exclusions"));
        for(String type:List.of("participants","variants","model_snps")) for(Object f:list(ex.get(type)))
            out.add("--"+Map.of("participants","remove","variants","exclude","model_snps","modelSnps").get(type)+"="+relative(worker,path(f,r.base())));
        var cal=object(j.get("calibration"));
        if(cal.get("kind").equals("chip")) out.add("--LDscoresUseChip");
        if(cal.get("kind").equals("reference")) { out.add("--LDscoresFile="+relative(worker,file(cal,"file",r))); out.add("--LDscoresCol="+atom(cal.get("column"))); if(bool(cal.get("match_bp"))) out.add("--LDscoresMatchBp"); }
        if(j.get("genetic_map")!=null) out.add("--geneticMapFile="+relative(worker,path(j.get("genetic_map"),r.base())));
        var dosage=object(j.get("dosages"));
        if(!list(dosage.get("files")).isEmpty()) { for(Object f:list(dosage.get("files"))) out.add("--dosageFile="+relative(worker,path(f,r.base()))); out.add("--dosageFidIidFile="+relative(worker,file(dosage,"sample_ids",r))); out.add("--statsFileDosageSnps=dosage.stats"); }
        var imp=object(j.get("impute2"));
        if(!list(imp.get("files")).isEmpty()) { out.add("--impute2FileList=../impute-files.txt"); out.add("--impute2FidIidFile="+relative(worker,file(imp,"sample_ids",r))); out.add("--impute2MinMAF="+token(imp.get("minimum_maf"))); out.add("--statsFileImpute2Snps=impute.stats"); }
        var bg=object(j.get("bgen"));
        if(!list(bg.get("files")).isEmpty()) { out.add("--bgenSampleFileList=../bgen-files.txt"); out.add("--bgenMinMAF="+token(bg.get("minimum_maf"))); out.add("--bgenMinINFO="+token(bg.get("minimum_info"))); out.add("--statsFileBgenSnps=bgen.stats"); }
        for(var e:object(j.get("options")).entrySet()) { String name=text(e.getKey()); if(BOOLEANS.contains(name)) {if(bool(e.getValue())) out.add("--"+name);} else out.add("--"+name+"="+token(e.getValue())); }
        return List.copyOf(out);
    }
    static void lists(Request r,Map<String,Object> j,Path folder) throws IOException {
        Path worker=folder.resolve("worker"); var imp=object(j.get("impute2")); var lines=new StringBuilder();
        for(Object value:list(imp.get("files"))) { var f=object(value); lines.append(integer(f.get("chromosome"),1,23)).append(' ').append(relative(worker,file(f,"file",r))).append('\n'); }
        if(!lines.isEmpty()) Files.writeString(folder.resolve("impute-files.txt"),lines.toString(),java.nio.charset.StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW);
        lines.setLength(0); var bgen=object(j.get("bgen"));
        for(Object value:list(bgen.get("files"))) {var f=object(value); lines.append(relative(worker,file(f,"file",r))).append(' ').append(relative(worker,file(f,"sample",r))).append('\n');}
        if(!lines.isEmpty()) Files.writeString(folder.resolve("bgen-files.txt"),lines.toString(),java.nio.charset.StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW);
    }
}
