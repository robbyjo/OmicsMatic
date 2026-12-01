/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.security.*;
import java.util.*;
import java.util.regex.Pattern;
import java.util.zip.GZIPInputStream;
import static org.jlinalg.cli.NextflowFiles.*;

/** Complete PLINK QC/sample masks and imputed-variant census, preserving original edition differences. */
final class BoltLmmWorkflowInputs {
    private BoltLmmWorkflowInputs() { }
    private static final Pattern DECIMAL=Pattern.compile("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");
    private static final Pattern FIELDS=Pattern.compile("[\\x09-\\x0D\\x20]+");
    @FunctionalInterface interface Line { void accept(String[] values,long index) throws IOException; }
    static final class Budget {
        final BoltLmmWorkflowData.Bounds limits;
        final long start=System.nanoTime();
        long decoded,rows;
        Budget(BoltLmmWorkflowData.Bounds b) { limits=b; }
        void check() throws IOException {
            if(Thread.currentThread().isInterrupted()) throw new InterruptedIOException("BOLT complete native census interrupted; no prefix admitted");
            if(System.nanoTime()-start>limits.timeout()*1_000_000_000L) throw new IOException("BOLT complete native census exceeded its declared wall time");
        }
        void bytes(long count) throws IOException { decoded=Math.addExact(decoded,count); if(decoded>limits.decodedBytes()) throw new IOException("Complete BOLT decoded audit byte capacity exceeded"); check(); }
        void row() throws IOException { if(++rows>limits.inputRows()) throw new IOException("Complete BOLT input audit row capacity exceeded"); check(); }
    }
    static InputStream input(Path path) throws IOException {
        if(!Files.isRegularFile(path,LinkOption.NOFOLLOW_LINKS) || !path.toRealPath().equals(path)) throw new BoltLmmWorkflowData.Unavailable("BOLT input is unavailable or noncanonical: "+path);
        InputStream stream=new BufferedInputStream(Files.newInputStream(path),65536);
        try { return path.toString().endsWith(".gz")?new GZIPInputStream(stream,65536):stream; }
        catch(IOException failure) { stream.close(); throw failure; }
    }
    static boolean lines(Path file,Budget budget,Line callback) throws IOException {
        long row=0; boolean terminated=true;
        try(var stream=new BufferedInputStream(input(file),65536); var buffer=new ByteArrayOutputStream()) {
            for(int c=stream.read();c>=0;c=stream.read()) {
                if((++budget.decoded&65535)==0) { if(budget.decoded>budget.limits.decodedBytes()) throw new IOException("Complete BOLT decoded capacity exceeded"); budget.check(); }
                if(c=='\n') { budget.row(); callback.accept(fields(utf8(buffer.toByteArray())),++row);buffer.reset();terminated=true; }
                else { if(buffer.size()>=budget.limits.lineBytes()) throw new IOException("BOLT complete line exceeds declared capacity"); buffer.write(c);terminated=false; }
            }
            if(buffer.size()!=0) { budget.row();callback.accept(fields(utf8(buffer.toByteArray())),++row); }
        }
        if(budget.decoded>budget.limits.decodedBytes()) throw new IOException("Complete BOLT decoded capacity exceeded");
        return terminated;
    }
    private static String[] fields(String line) throws IOException {
        if(line.indexOf('\0')>=0 || line.indexOf('\uFEFF')>=0) throw new IOException("BOLT text input contains NUL/BOM; no rewriting is performed");
        String stripped=line.strip(); if(stripped.isEmpty()) throw new IOException("Blank BOLT input record; provide explicit well-formed source records");
        return FIELDS.split(stripped);
    }
    static double numeric(String value) throws IOException {
        if(!DECIMAL.matcher(value).matches()) throw new IOException("Invalid BOLT numeric input token: "+value);
        try { double n=Double.parseDouble(value);if(Double.isFinite(n))return n; }
        catch(NumberFormatException ignored) { /* Uniform source-profile error below. */ }
        throw new IOException("Nonfinite BOLT input; no silently repaired value");
    }
    static int whole(String token) throws IOException {
        try { if(!token.matches("[0-9]+"))throw new NumberFormatException();return Integer.parseInt(token); }
        catch(NumberFormatException error) { throw new IOException("Invalid/non-int32 BOLT coordinate/count",error); }
    }
    static int chrom(String value) throws IOException {
        if(Set.of("X","XY","PAR1","PAR2").contains(value)) return 23;
        int c=whole(value); if(c<1 || c>23) throw new BoltLmmWorkflowData.Unavailable("Original human association profile requires chromosomes1-22 or X/XY/PAR1/PAR2");return c;
    }
    private static int legacyChrom(String value) throws IOException {
        if(value.matches("[0-9]+"))return whole(value);
        return switch(value){case "X"->23;case "Y"->24;case "XY"->25;case "MT"->26;default->-1;};
    }
    static Object ieee(double n) { return Double.isFinite(n)?n:Double.isNaN(n)?"NaN":n>0?"+Inf":"-Inf"; }
    static String key(String fid,String iid) { return fid+'\t'+iid; }
    static final class Sample {
        String fid,iid;
        boolean removed,genotype=true,phenotype=true,covariate=true;
        int missing;
        boolean used() { return !removed && genotype && phenotype && covariate; }
        Map<String,Object> metadata(int index) { return Map.of("fam_index",index,"fid",fid,"iid",iid,"explicitly_removed",removed,
            "genotype_qc_pass",genotype,"phenotype_present",phenotype,"covariates_present_or_indicated",covariate,"source_missing_model_genotypes",missing,"used",used()); }
    }
    static final class Variant {
        String format,id,a1,a0,reason="included";
        int chromosome,position,index;
        double genpos,freq,missing,info=Double.NaN;
        boolean model;
        boolean included() { return reason.equals("included"); }
        Map<String,Object> metadata() {
            var m=new LinkedHashMap<String,Object>();m.put("format",format);m.put("source_index",index);m.put("id",id);
            m.put("chromosome",chromosome);m.put("position",position);m.put("allele1",a1);m.put("allele0",a0);m.put("input_genetic_position",ieee(genpos));
            m.put("source_disposition",reason);m.put("model_snp_before_covariate_projection",model);
            m.put("expected_a1_frequency",ieee(freq));m.put("expected_missing_fraction",ieee(missing));m.put("expected_info",ieee(info));return m;
        }
    }
    record Snapshot(List<Sample> samples,Map<String,List<Variant>> variants,int modelSnps,int genotypeSamples,
                    int phenotypeSamples,int usedSamples,long decodedBytes,long inputVisits,String edition) {
        Map<String,Object> summary() {
            var counts=new TreeMap<String,Object>();for(var e:variants.entrySet()) counts.put(e.getKey(),Map.of("complete_input_rows",e.getValue().size(),"expected_output_rows",e.getValue().stream().filter(Variant::included).count()));
            return Map.of("edition",edition,"fam_samples",samples.size(),"genotype_samples",genotypeSamples,"phenotype_samples",phenotypeSamples,
                "used_samples",usedSamples,"model_snps_before_covariate_projection",modelSnps,"formats",counts,"decoded_audit_bytes",decodedBytes,
                "input_row_visits",inputVisits,"edition21_nonmodel_missingness_count_preserved",edition.equals("2.1"));
        }
    }
    static Snapshot census(BoltLmmWorkflowData.Request r,Map<String,Object> job) throws IOException {
        var budget=new Budget(r.bounds()); var samples=new ArrayList<Sample>(); var lookup=new LinkedHashMap<String,Integer>();
        var genotype=object(job.get("genotype"));
        lines(BoltLmmWorkflowData.file(genotype,"fam",r),budget,(f,line)->{
            if(f.length<6 || samples.size()>=r.bounds().samples()) throw new IOException("Complete BOLT FAM fields/sample capacity exceeded");
            Sample s=new Sample();s.fid=f[0];s.iid=f[1];numeric(f[5]);
            if(lookup.putIfAbsent(key(s.fid,s.iid),samples.size())!=null) throw new IOException("Ambiguous duplicate FAM FID/IID; no silent overwrite");samples.add(s);
        });
        if(samples.size()<2)throw new IOException("Nonempty quantitative BOLT cohort requires at least two samples");
        var exclusions=object(job.get("exclusions")); var excluded=new HashSet<String>(); var model=new HashSet<String>();
        for(Object path:list(exclusions.get("participants"))) lines(BoltLmmWorkflowData.path(path,r.base()),budget,(f,line)->{
            if(f.length<2)throw new IOException("Participant exclusion needs FID IID");Integer index=lookup.get(key(f[0],f[1]));if(index!=null)samples.get(index).removed=true;
        });
        for(String kind:List.of("variants","model_snps")) for(Object path:list(exclusions.get(kind))) lines(BoltLmmWorkflowData.path(path,r.base()),budget,(f,line)->{
            (kind.equals("variants")?excluded:model).add(f[0]);
        });
        boolean restrict=!list(exclusions.get("model_snps")).isEmpty(); var bed=new ArrayList<Variant>(); var ids=new HashSet<String>();
        var pairCounts=new ArrayList<Integer>();int[] last={0,0};
        for(Object value:list(genotype.get("chromosomes"))) {
            var pair=object(value);int start=bed.size();
            lines(BoltLmmWorkflowData.file(pair,"bim",r),budget,(f,line)->{
                if(f.length!=6 || bed.size()>=r.bounds().variants())throw new IOException("Complete BOLT BIM fields/variant capacity exceeded");
                Variant v=new Variant();v.format="bed";v.index=bed.size();v.chromosome=r.edition().equals("2.1")?legacyChrom(f[0]):chrom(f[0]);v.id=f[1];v.genpos=numeric(f[2]);v.position=whole(f[3]);v.a1=f[4];v.a0=f[5];
                if(v.genpos<0)throw new IOException("Negative genetic coordinate");
                if(!r.edition().equals("2.1") || v.chromosome>=1 && v.chromosome<=22) {
                    if(v.chromosome<last[0] || v.chromosome==last[0] && v.position<last[1])throw new IOException("Original BOLT chromosomes/positions must be ordered; no sorting is implicit");
                    last[0]=v.chromosome;last[1]=v.position;
                }
                if(!ids.add(v.id))v.reason="source-duplicate-id-masked";
                else if((v.chromosome<1 || v.chromosome>22) && r.edition().equals("2.1"))v.reason="source21-nonautosomal-exclusion";
                else if(excluded.contains(v.id))v.reason="explicit-variant-exclusion";
                v.model=v.included() && (!restrict || model.contains(v.id));bed.add(v);
            });pairCounts.add(bed.size()-start);
        }
        if(bed.isEmpty())throw new IOException("Empty BOLT genotype variant population");
        double maxSnp=option(job,"maxMissingPerSnp",0.1),maxIndividual=option(job,"maxMissingPerIndiv",0.1);
        int retained=(int)samples.stream().filter(s->!s.removed).count();if(retained<2)throw new IOException("Participant exclusions leave no BOLT population");
        bed(r,job,budget,samples,bed,pairCounts,(v,counts)->{
            if(!v.included())return;int missing=0;for(int n=0;n<samples.size();n++)if(!samples.get(n).removed && counts[n]==9)missing++;
            if((double)missing/retained>maxSnp) {v.reason="source-snp-missingness-exclusion";v.model=false;return;}
            if(v.model || r.edition().equals("2.1"))for(int n=0;n<samples.size();n++)if(!samples.get(n).removed && counts[n]==9)samples.get(n).missing++;
        });
        int m=(int)bed.stream().filter(v->v.model).count();if(m<2)throw new IOException("No sufficient source model-SNP population after complete QC");
        for(Sample s:samples)if(!s.removed && s.missing>maxIndividual*m)s.genotype=false;
        int genotypeSamples=(int)samples.stream().filter(s->!s.removed && s.genotype).count();
        var phenotype=object(job.get("phenotype"));var phenotypes=table(BoltLmmWorkflowData.file(phenotype,"file",r),budget);
        int phenotypeColumn=column(phenotypes.header,text(phenotype.get("column")));
        for(Sample s:samples) {String[] values=phenotypes.rows.get(key(s.fid,s.iid));s.phenotype=values!=null && !missing(values[phenotypeColumn],true);}
        int phenotypeSamples=(int)samples.stream().filter(s->!s.removed && s.genotype && s.phenotype).count();
        var cov=object(job.get("covariates"));
        if(cov.get("file")!=null) {
            var values=table(BoltLmmWorkflowData.file(cov,"file",r),budget);var columns=new LinkedHashMap<Integer,Boolean>();
            for(Object c:list(cov.get("categorical")))columns.put(column(values.header,text(c)),false);
            for(Object c:list(cov.get("quantitative")))columns.put(column(values.header,text(c)),true);
            for(Sample s:samples) {String[] row=values.rows.get(key(s.fid,s.iid));boolean absent=row==null;
                if(row!=null)for(var c:columns.entrySet())absent|=missing(row[c.getKey()],c.getValue());
                s.covariate=!absent || BoltLmmWorkflowData.bool(cov.get("missing_indicators"));}
        }
        int used=(int)samples.stream().filter(Sample::used).count();if(used<2)throw new IOException("Phenotype/covariate/genotype exclusions leave no BOLT population");
        bed(r,job,budget,samples,bed,pairCounts,(v,counts)->{double sum=0;int called=0;for(int n=0;n<counts.length;n++)if(samples.get(n).used() && counts[n]!=9){sum+=counts[n];called++;}v.freq=sum/(2*called);v.missing=1-(double)called/used;});
        var variants=new LinkedHashMap<String,List<Variant>>();variants.put("bed",bed);
        imputed(r,job,budget,samples,lookup,variants,false);imputed(r,job,budget,samples,lookup,variants,true);
        var bgen=new ArrayList<Variant>();var bg=object(job.get("bgen"));
        for(Object value:list(bg.get("files"))) {
            var files=object(value);var sampleIds=sampleIds(BoltLmmWorkflowData.file(files,"sample",r),budget,lookup,samples,true);
            BoltLmmWorkflowBgen.read(BoltLmmWorkflowData.file(files,"file",r),budget,sampleIds,samples,
                BoltLmmWorkflowData.number(bg.get("minimum_maf")),BoltLmmWorkflowData.number(bg.get("minimum_info")),bgen);
        }
        if(!list(bg.get("files")).isEmpty())variants.put("bgen",bgen);
        return new Snapshot(samples,variants,m,genotypeSamples,phenotypeSamples,used,budget.decoded,budget.rows,r.edition());
    }
    static double option(Map<String,Object> job,String name,double defaultValue) throws IOException {
        var options=object(job.get("options"));return options.containsKey(name)?BoltLmmWorkflowData.number(options.get(name)):defaultValue;
    }
    private record Table(String[] header,Map<String,String[]> rows) { }
    private static Table table(Path file,Budget budget) throws IOException {
        String[][] header={null};var rows=new LinkedHashMap<String,String[]>();
        lines(file,budget,(f,line)->{
            if(line==1) {if(f.length<3 || !f[0].equals("FID") || !f[1].equals("IID") || new HashSet<>(List.of(f)).size()!=f.length)throw new IOException("Unique BOLT phenotype/covariate header must start FID IID");header[0]=f;return;}
            if(f.length!=header[0].length || rows.putIfAbsent(key(f[0],f[1]),f)!=null)throw new IOException("Ambiguous duplicate/incomplete BOLT phenotype/covariate row; no overwrite");
        });if(header[0]==null)throw new IOException("Empty phenotype/covariate table");return new Table(header[0],rows);
    }
    private static int column(String[] names,String wanted) throws IOException {for(int i=2;i<names.length;i++)if(names[i].equals(wanted))return i;throw new IOException("Requested BOLT column missing: "+wanted);}
    private static boolean missing(String value,boolean quantitative) throws IOException {
        if(value.equals("NA"))return true;if(quantitative)return numeric(value)==-9;
        try{return numeric(value)==-9;}catch(IOException ignored){return false;}
    }
    @FunctionalInterface private interface BedRow {void accept(Variant v,int[] counts) throws IOException;}
    private static void bed(BoltLmmWorkflowData.Request r,Map<String,Object> job,Budget budget,List<Sample> samples,List<Variant> variants,List<Integer> counts,BedRow callback) throws IOException {
        int[] genotypes=new int[samples.size()];int row=0,pair=0;int bytes=(samples.size()+3)/4;
        for(Object value:list(object(job.get("genotype")).get("chromosomes"))) {
            var g=object(value);try(var input=new DataInputStream(input(BoltLmmWorkflowData.file(g,"bed",r)))) {
                if(input.readUnsignedByte()!=0x6c || input.readUnsignedByte()!=0x1b || input.readUnsignedByte()!=1)throw new IOException("Invalid SNP-major PLINK BED header");budget.bytes(3);
                byte[] packed=new byte[bytes];
                for(int m=0;m<counts.get(pair);m++) { input.readFully(packed);budget.bytes(bytes);budget.row();
                    for(int n=0;n<genotypes.length;n++){int bits=(packed[n>>2]>>>((n&3)*2))&3;genotypes[n]=switch(bits){case 0->2;case 1->9;case 2->1;default->0;};}
                    callback.accept(variants.get(row++),genotypes);
                }if(input.read()!=-1)throw new IOException("Extra bytes after complete BED cohort");
            }pair++;
        }
    }
    static int[] sampleIds(Path file,Budget budget,Map<String,Integer> lookup,List<Sample> samples,boolean oxford) throws IOException {
        var ids=new ArrayList<Integer>();var seen=new HashSet<String>();
        lines(file,budget,(f,line)->{if(oxford && line<=2)return;if(f.length<2)throw new IOException("Imputed sample file needs FID IID");
            String key=key(f[0],f[1]);if(!seen.add(key))throw new IOException("Duplicate imputed FID/IID would make input order ambiguous");ids.add(lookup.getOrDefault(key,-1));
            if(ids.size()>budget.limits.samples())throw new IOException("Complete imputed sample population exceeds capacity");});
        if(ids.isEmpty())throw new IOException("Empty imputed sample file");
        for(Sample s:samples)if(!s.removed && !seen.contains(key(s.fid,s.iid)))throw new IOException("A nonremoved PLINK participant is absent from the declared imputed sample population");
        return ids.stream().mapToInt(Integer::intValue).toArray();
    }
    private static void imputed(BoltLmmWorkflowData.Request r,Map<String,Object> job,Budget budget,List<Sample> samples,Map<String,Integer> lookup,Map<String,List<Variant>> variants,boolean probabilities) throws IOException {
        var data=object(job.get(probabilities?"impute2":"dosages"));if(list(data.get("files")).isEmpty())return;
        int[] indices=sampleIds(BoltLmmWorkflowData.file(data,"sample_ids",r),budget,lookup,samples,false);
        var result=new ArrayList<Variant>();
        for(Object value:list(data.get("files"))) {
            Path file;int chromosome=0;
            if(probabilities){var pair=object(value);file=BoltLmmWorkflowData.file(pair,"file",r);chromosome=(int)integer(pair.get("chromosome"),1,23);}
            else file=BoltLmmWorkflowData.path(value,r.base());final int fixed=chromosome;
            boolean newline=lines(file,budget,(fields,line)->{
                int expected=5+indices.length*(probabilities?3:1);
                if(fields.length!=expected || result.size()>=r.bounds().variants())throw new IOException("Complete imputed genotype columns/variant capacity differ");
                Variant v=new Variant();v.format=probabilities?"impute":"dosage";v.index=result.size();v.id=fields[probabilities?1:0];v.chromosome=probabilities?fixed:r.edition().equals("2.1")?legacyChrom(fields[1]):chrom(fields[1]);v.position=whole(fields[2]);v.a1=fields[3];v.a0=fields[4];
                if(v.chromosome<1)throw new BoltLmmWorkflowData.Unavailable("Unrecognized imputed chromosome has no qualified association contract; no identifier rewriting");
                double sum=0,variance=0,selected=0;int called=0,selectedCalled=0,selectedCount=0;
                for(int i=0;i<indices.length;i++) {
                    double dosage;
                    if(probabilities) {
                        double p11=numeric(fields[5+3*i]),p10=numeric(fields[6+3*i]),p00=numeric(fields[7+3*i]);
                        if(p11<0 || p11>1 || p10<0 || p10>1 || p00<0 || p00>1)throw new IOException("IMPUTE2 probabilities must be in[0,1]; no normalization is added");
                        double total=p11+p10+p00;dosage=total>=0.95?(2*p11+p10)/total:-9;
                        if(total>=0.95){sum+=dosage;variance+=(4*p11+p10)/total-dosage*dosage;called++;}
                    } else {dosage=numeric(fields[5+i]);if(dosage!=-9 && (dosage<0 || dosage>2))throw new IOException("Dosages must be in[0,2] or the literal missing value-9");}
                    if(indices[i]>=0 && samples.get(indices[i]).used()) {selectedCount++;if(dosage!=-9){selected+=dosage;selectedCalled++;}}
                }
                if(selectedCount==0)throw new IOException("No included participants match the imputed sample file");
                v.freq=selected/(2*selectedCalled);v.missing=1-(double)selectedCalled/selectedCount;
                if(probabilities) { double theta=sum/(2*called);v.info=theta==0 || theta==1?1:1-variance/(2*called*theta*(1-theta));
                    if(!(Math.min(theta,1-theta)>=BoltLmmWorkflowData.number(data.get("minimum_maf"))))v.reason="source-impute2-maf-exclusion";
                }result.add(v);
            });
            if(probabilities && !newline)throw new BoltLmmWorkflowData.Unavailable("Original fast IMPUTE2 streaming requires complete newline-terminated records in this profile; supply an explicitly corrected new input, without hidden newline insertion");
        }
        variants.put(probabilities?"impute":"dosage",result);
    }
    static Map<String,Pin> render(Snapshot snapshot,Path destination) throws IOException {
        var pins=new TreeMap<String,Pin>();
        Iterable<Object> samples=()->java.util.stream.IntStream.range(0,snapshot.samples().size())
            .mapToObj(i->(Object)snapshot.samples().get(i).metadata(i)).iterator();
        pins.put("samples.jsonl",renderLines(samples,destination==null?null:destination.resolve("samples.jsonl")));
        Iterable<Object> variants=()->snapshot.variants().values().stream().flatMap(Collection::stream).map(v->(Object)v.metadata()).iterator();
        pins.put("input-variants.jsonl",renderLines(variants,destination==null?null:destination.resolve("input-variants.jsonl")));
        byte[] summary=(NextflowJson.json(snapshot.summary())+"\n").getBytes(StandardCharsets.UTF_8);pins.put("input-census.json",new Pin(summary.length,sha(summary)));
        if(destination!=null)Files.write(destination.resolve("input-census.json"),summary,StandardOpenOption.CREATE_NEW);return pins;
    }
    static Pin renderLines(Iterable<?> values,Path path) throws IOException {
        MessageDigest digest;try{digest=MessageDigest.getInstance("SHA-256");}catch(NoSuchAlgorithmException impossible){throw new AssertionError(impossible);}
        long count=0;try(var output=path==null?OutputStream.nullOutputStream():new BufferedOutputStream(Files.newOutputStream(path,StandardOpenOption.CREATE_NEW))) {
            for(Object value:values) {byte[] raw=(NextflowJson.json(value)+"\n").getBytes(StandardCharsets.UTF_8);output.write(raw);digest.update(raw);count=Math.addExact(count,raw.length);}
        }return new Pin(count,HexFormat.of().formatHex(digest.digest()));
    }
}
