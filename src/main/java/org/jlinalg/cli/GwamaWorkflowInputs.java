/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.math.RoundingMode;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;
import java.util.zip.GZIPInputStream;
import static org.jlinalg.cli.NextflowFiles.*;

/** Whole original-reader census and literal source contribution/allele/filter projection. */
final class GwamaWorkflowInputs {
    private GwamaWorkflowInputs() { }
    private static final Pattern DECIMAL=Pattern.compile("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");
    static final class Row {
        int study;long ordinal,line;String id,rawEa,rawNea,strand,ea,nea,orientation="not-contributed";
        double beta,se,eaf,alignedBeta,alignedEaf,adjustedSe;int n;boolean imputed,validAlleles,validEffect,included;int referenceChanges;
        final List<Integer> filterHits=new ArrayList<>();final List<String> decisions=new ArrayList<>();
        Map<String,Object> metadata(){
            var m=new LinkedHashMap<String,Object>();m.put("cohort_index",study);m.put("row_ordinal",ordinal);m.put("physical_line_zero_based",line);m.put("marker",id);
            m.put("raw_ea",rawEa);m.put("raw_nea",rawNea);m.put("raw_strand",strand);m.put("source_ea",ea);m.put("source_nea",nea);
            m.put("source_n",n);m.put("source_eaf",eaf);m.put("source_beta",beta);m.put("source_se",se);m.put("source_imputed",imputed);
            m.put("filter_hits",filterHits);m.put("source_decisions",decisions);m.put("included",included);m.put("orientation",orientation);
            m.put("source_reference_reassignments",referenceChanges);
            if(included){m.put("aligned_beta",alignedBeta);m.put("aligned_eaf",alignedEaf);m.put("input_gc_adjusted_se",adjustedSe);}return m;
        }
    }
    static final class Study {
        int index;String label,reader,sex;List<String> header;Map<String,Integer> columns;final List<Row> rows=new ArrayList<>();
        long physicalLines,accepted,wrongAlleles,effectProblems,multiple,strandProblems,metadataErrors;long[] filtered;
        double directLambda=1,imputedLambda=1;int directCount,imputedCount;boolean gcInitialized;
        final List<String> warnings=new ArrayList<>();
        Map<String,Object> metadata(){
            var m=new LinkedHashMap<String,Object>();m.put("index",index);m.put("label",label);m.put("reader",reader);m.put("sex",sex);m.put("header_tokens",header);m.put("last_matching_header_indices",columns);
            m.put("physical_lines",physicalLines);m.put("complete_rows",rows.size());m.put("source_accepted",accepted);m.put("source_wrong_alleles",wrongAlleles);m.put("source_effect_problems",effectProblems);
            m.put("source_duplicate_rows",multiple);m.put("source_strand_or_frequency_problems",strandProblems);m.put("source_metadata_error_rows",metadataErrors);m.put("source_filter_hit_counts",filtered);
            m.put("input_gc_initialized",gcInitialized);m.put("direct_lambda",directLambda);m.put("imputed_lambda",imputedLambda);m.put("direct_count",directCount);m.put("imputed_count",imputedCount);m.put("warnings",warnings);return m;
        }
    }
    static final class Marker {
        final String id;String ea="N",nea="N";int chromosome=-9,position=-9;
        final List<Row> rows=new ArrayList<>();double eaf,maleEaf,femaleEaf;long n,maleN,femaleN;boolean nKnown=true;
        Marker(String value){id=value;}
        void updateFrequency(Row row,String sex)throws IOException {
            double a=row.alignedEaf;
            if(row.n>0){
                if(n+row.n>Integer.MAX_VALUE)throw new IOException("Original GWAMA int32 sample-count sum would overflow; no result admitted");
                if(a>0)eaf=(eaf*n+a*row.n)/(n+row.n);n+=row.n;
                if("M".equals(sex)){if(a>0)maleEaf=(maleEaf*maleN+a*row.n)/(maleN+row.n);maleN+=row.n;}
                if("F".equals(sex)){if(a>0)femaleEaf=(femaleEaf*femaleN+a*row.n)/(femaleN+row.n);femaleN+=row.n;}
            }else{if(a>0)eaf=eaf>0?(eaf+a)/2:a;nKnown=false;}
        }
    }
    record Plan(List<Study> studies,LinkedHashMap<String,Marker> markers,long decodedBytes,long mapRows,long ignoredMapRows,long allRows) { }
    private static void check()throws InterruptedIOException {if(Thread.currentThread().isInterrupted())throw new InterruptedIOException("GWAMA complete input census interrupted; no prefix admitted");}

    static Plan read(Path root,GwamaWorkflowData.Request r,String platform)throws IOException {
        var studies=new ArrayList<Study>();long[] total={0,0};
        for(int i=0;i<r.cohorts().size();i++){
            var cohort=r.cohorts().get(i);var s=new Study();s.index=i;s.label=cohort.label();s.reader=cohort.reader();s.sex=cohort.sex();s.filtered=new long[list(r.options().get("filters")).size()];
            Path path=root.resolve("inputs/"+GwamaWorkflowData.name(i,cohort));
            try(var cursor=new Lines(path,s.reader.equals("gz"),platform.equals("Windows"),r.bounds(),total)){
                String line;long physical=0;
                while((line=cursor.next())!=null){
                    var tokens=tokens(line);
                    if(physical==0){
                        s.header=List.copyOf(tokens);s.columns=columns(tokens,r);
                        for(String role:required(r))if(s.columns.getOrDefault(role,-1)<0)throw new IOException("Original GWAMA mandatory header not recognized in cohort "+i+": "+role+"; gzip retains LF in its final token, and no header/row prefix may be skipped");
                        for(Object raw:list(r.options().get("filters"))){String column=text(object(raw).get("column"));if(last(tokens,List.of(column))<0)throw new IOException("Declared original GWAMA exclusion column is unrecognized: "+column);}
                        if(s.reader.equals("gz")&&tokens.stream().anyMatch(t->t.indexOf('\n')>=0))s.warnings.add("Original gzgets retains LF inside the last header token. This literal token and its resulting optional-column omissions are preserved, not repaired.");
                    }else if(!tokens.isEmpty()){
                        if(tokens.size()!=s.header.size())throw new IOException("Original GWAMA row/header width differs in cohort "+i+" physical line "+physical+"; source can skip or index an incomplete row, so no prefix is admitted");
                        if(++total[1]>r.bounds().rows())throw new IOException("Complete GWAMA input-row capacity exceeded; no prefix admitted");
                        Row row=parse(tokens,s,r,physical);s.rows.add(row);
                        if(physical==1)s.gcInitialized=true;
                    }
                    physical++;
                }
                s.physicalLines=physical;
            }
            if(s.header==null)throw new IOException("GWAMA input has no first physical header line");
            if(GwamaWorkflowData.flag(r,"input_genomic_control")&&!s.rows.isEmpty()&&!s.gcInitialized)throw new IOException("Original input-GC initialization is skipped after an empty first data line; no silently uncorrected cohort admitted");
            if(GwamaWorkflowData.flag(r,"input_genomic_control")&&s.gcInitialized){
                var direct=new ArrayList<Double>();var imputed=new ArrayList<Double>();
                for(Row row:s.rows)if(row.validEffect){double x=(row.beta*row.beta)/(row.se*row.se);if(!Double.isFinite(x))throw new IOException("Original input-GC chi-square overflow; no result admitted");(row.imputed?imputed:direct).add(x);}
                s.directCount=direct.size();s.imputedCount=imputed.size();s.directLambda=medianLambda(direct,false);s.imputedLambda=medianLambda(imputed,false);
                for(double lambda:new double[]{s.directLambda,s.imputedLambda})if(new BigDecimal(lambda).setScale(4,RoundingMode.HALF_EVEN).toPlainString().length()>=11)
                    throw new IOException("Original input-GC lambda would overflow its 11-byte sprintf buffer; no original execution or result is admitted. Diagnose the effect/SE scale and use a separately qualified implementation for this population; no clamping or prefix selected");
            }
            studies.add(s);
        }
        var markers=new LinkedHashMap<String,Marker>();
        for(Study s:studies){
            var seen=new HashSet<String>();
            for(Row row:s.rows){
                check();if(!row.validAlleles){s.wrongAlleles++;row.decisions.add("source-invalid-single-base-alleles");}
                if(!row.validEffect){s.effectProblems++;row.decisions.add("source-invalid-finite-effect-or-se");}
                if(!row.filterHits.isEmpty())row.decisions.add("source-exclusion-filter");
                if(!row.validAlleles||!row.validEffect||!row.filterHits.isEmpty())continue;
                if(!seen.add(row.id)){s.multiple++;row.decisions.add("source-duplicate-eligible-marker-in-cohort");continue;}
                Marker m=markers.get(row.id);
                if(m==null){if(markers.size()>=r.bounds().markers())throw new IOException("Complete GWAMA marker-union capacity exceeded");m=new Marker(row.id);markers.put(row.id,m);}
                if(m.ea.equals("N")){if(!m.rows.isEmpty()&&!m.ea.equals(row.ea))row.referenceChanges++;m.ea=row.ea;}
                if(m.nea.equals("N")){if(!m.rows.isEmpty()&&!m.nea.equals(row.nea))row.referenceChanges++;m.nea=row.nea;}
                int sign=0;boolean complement=false;
                if(m.ea.equals(row.ea)&&m.nea.equals(row.nea)){sign=1;row.orientation="same";}
                else if(m.ea.equals(row.nea)&&m.nea.equals(row.ea)){sign=-1;row.orientation="swap";}
                else if(m.ea.equals(flip(row.ea))&&m.nea.equals(flip(row.nea))){sign=1;complement=true;row.orientation="source-implicit-complement";}
                else if(m.ea.equals(flip(row.nea))&&m.nea.equals(flip(row.ea))){sign=-1;complement=true;row.orientation="source-implicit-complement-and-swap";}
                if(sign==0){s.wrongAlleles++;row.decisions.add("source-incompatible-cross-cohort-alleles");continue;}
                if(complement)s.strandProblems++;
                row.alignedBeta=sign*row.beta;row.alignedEaf=row.eaf>0?(sign==1?row.eaf:1-row.eaf):0;
                double lambda=row.imputed?s.imputedLambda:s.directLambda;
                row.adjustedSe=row.se*(GwamaWorkflowData.flag(r,"input_genomic_control")?Math.sqrt(Math.max(1,lambda)):1);
                if(!Double.isFinite(row.adjustedSe)||row.adjustedSe<=0)throw new IOException("Original input-GC adjusted SE cannot be represented; no result admitted");
                if(Math.abs(m.eaf-row.alignedEaf)>0.3&&m.eaf>0&&row.alignedEaf>0)s.strandProblems++;
                m.updateFrequency(row,s.sex);row.included=true;row.decisions.add("source-contributed");m.rows.add(row);s.accepted++;
            }
        }
        long[] map={0,0};
        if(r.markerMap()!=null){
            try(var cursor=new Lines(root.resolve("inputs/marker.map"),false,platform.equals("Windows"),r.bounds(),total)){
                String line;long physical=0;
                while((line=cursor.next())!=null){var cells=tokens(line);if(physical>0){
                    if(cells.size()>2){if(++total[1]>r.bounds().rows())throw new IOException("Complete study/map row capacity exceeded");map[0]++;
                        int chromosome=integerToken(cells.get(0)),position=integerToken(cells.get(cells.size()==3?2:3));Marker m=markers.get(cells.get(1));
                        if(m!=null){m.chromosome=chromosome;m.position=position;}else map[1]++;
                    }else map[1]++;
                }physical++;}
            }
        }
        if(GwamaWorkflowData.flag(r,"output_genomic_control")){
            if(markers.size()<2)throw new IOException("Original output-GC median is undefined for zero/single retained marker; no result admitted");
            if(GwamaWorkflowData.flag(r,"sex_analysis"))for(String sex:List.of("M","F")){
                long count=markers.values().stream().filter(m->m.rows.stream().anyMatch(row->sex.equals(studies.get(row.study).sex))).count();
                if(count<3)throw new IOException("Original sex-specific output-GC median indexes before the population for zero, one or two retained markers; each declared stratum requires at least three markers, and no result is admitted");
            }
        }
        return new Plan(List.copyOf(studies),markers,total[0],map[0],map[1],studies.stream().mapToLong(s->s.rows.size()).sum());
    }
    static double medianLambda(List<Double> values,boolean output)throws IOException {
        if(values.isEmpty()){if(output)throw new IOException("Original output GC has no complete marker population");return 1;}
        Collections.sort(values);int n=values.size();
        if(output&&n<2)throw new IOException("Original odd output-GC median indexes before the singleton population");
        double median=n%2==0?(values.get(n/2-1)+values.get(n/2))/2:values.get(output?n/2-1:n/2);
        double lambda=median/0.4549364;if(!Double.isFinite(lambda))throw new IOException("Original GC median overflow; no result admitted");return lambda;
    }
    static double stratumOutputLambda(List<Double> values)throws IOException {
        Collections.sort(values);int n=values.size();
        if(n<3)throw new IOException("Original stratum output-GC median indexes outside the population for fewer than three markers");
        double median=n%2==0?(values.get((n-1)/2-1)+values.get((n-1)/2))/2:values.get(n/2-1);
        double lambda=median/0.4549364;if(!Double.isFinite(lambda))throw new IOException("Original stratum output-GC median overflow");return lambda;
    }
    private static List<String> required(GwamaWorkflowData.Request r){var names=new ArrayList<String>();names.add("marker");if(!GwamaWorkflowData.flag(r,"no_alleles"))names.addAll(List.of("ea","nea"));names.addAll(GwamaWorkflowData.flag(r,"quantitative")?List.of("beta","se"):List.of("or","or_95l"));return names;}
    private static Map<String,Integer> columns(List<String> header,GwamaWorkflowData.Request r)throws IOException {
        var result=new TreeMap<String,Integer>();var extra=object(r.options().get("column_aliases"));
        for(var e:GwamaWorkflowData.ALIASES.entrySet()){
            var names=new ArrayList<String>();names.add(e.getValue());if(extra.containsKey(e.getKey()))for(Object name:list(extra.get(e.getKey())))names.add(text(name));result.put(e.getKey(),last(header,names));
        }
        result.put("imputed",last(header,List.of("IMPUTED")));if(GwamaWorkflowData.flag(r,"no_alleles")){result.put("ea",-1);result.put("nea",-1);}return Collections.unmodifiableMap(result);
    }
    static int last(List<String> header,List<String> aliases){int found=-1;for(int i=0;i<header.size();i++)for(String a:aliases)if(header.get(i).toUpperCase(Locale.ROOT).equals(a.toUpperCase(Locale.ROOT)))found=i;return found;}
    static List<String> tokens(String source){var result=new ArrayList<String>();String s=source.replace('\r',' ').replace('\t',' ');int start=0;
        for(int i=0;i<=s.length();i++)if(i==s.length()||s.charAt(i)==' '){if(i>start)result.add(s.substring(start,i));start=i+1;}return result;}
    private static String cell(List<String> c,Study s,String name){int i=s.columns.getOrDefault(name,-1);return i<0?null:c.get(i);}
    private static Row parse(List<String> c,Study s,GwamaWorkflowData.Request request,long line)throws IOException {
        var r=new Row();r.study=s.index;r.ordinal=s.rows.size();r.line=line;r.id=cell(c,s,"marker");
        if(r.id.indexOf('\n')>=0)throw new GwamaWorkflowData.Unavailable("Original gz reader placed LF in a marker identifier; this source-output layout has no qualified unambiguous row contract, and identifiers are not repaired");
        r.rawEa=cell(c,s,"ea");r.rawNea=cell(c,s,"nea");r.ea=r.rawEa==null?"N":numericAllele(r.rawEa.toUpperCase(Locale.ROOT));r.nea=r.rawNea==null?"N":numericAllele(r.rawNea.toUpperCase(Locale.ROOT));
        r.validAlleles=GwamaWorkflowData.flag(request,"no_alleles")||GwamaWorkflowData.flag(request,"indel_alleles")||dna(r.ea,r.nea);
        r.strand=cell(c,s,"strand");if("-".equals(r.strand)&&(!GwamaWorkflowData.flag(request,"indel_alleles")||s.reader.equals("gz")&&dna(r.ea,r.nea))){r.ea=flip(r.ea);r.nea=flip(r.nea);}
        String eaf=cell(c,s,"eaf"),n=cell(c,s,"n");double ef=eaf==null?-9:number(eaf);int ns=n==null?-9:integerToken(n);r.eaf=ef>0&&ef<1?ef:-9;r.n=ns>0?ns:-9;
        if(eaf!=null&&(ef<=0||ef>=1)){s.metadataErrors++;r.decisions.add("source-invalid-frequency-value-not-used");}
        if(n!=null&&ns<=0){s.metadataErrors++;r.decisions.add("source-invalid-n-value-not-used");}
        String imp=cell(c,s,"imputed");if(imp!=null&&!Set.of("0","1").contains(imp))throw new IOException("Original IMPUTED value must be exactly0 or1; malformed binary input can index an absent BETA column while reporting this error");r.imputed="1".equals(imp);
        if(GwamaWorkflowData.flag(request,"quantitative")){r.beta=number(cell(c,s,"beta"));r.se=number(cell(c,s,"se"));r.validEffect=r.se>0;}
        else{double or=number(cell(c,s,"or")),lo=number(cell(c,s,"or_95l"));r.validEffect=or>0&&lo>0&&lo<or;r.beta=r.validEffect?Math.log(or):-9;r.se=r.validEffect?(Math.log(or)-Math.log(lo))/1.96:-9;
            if(r.validEffect&&r.se<=0)throw new IOException("Original binary log-CI conversion loses positive SE precision; no numerical result admitted");}
        if(!Double.isFinite(r.beta)||!Double.isFinite(r.se))throw new IOException("Original effect/SE conversion is nonfinite; no result admitted");
        int fi=0;for(Object raw:list(request.options().get("filters"))){var f=object(raw);int at=last(s.header,List.of(text(f.get("column"))));
            double x=number(c.get(at)),limit=GwamaWorkflowData.numeric(f.get("value"));if(filtered(x,text(f.get("operator")),limit)){r.filterHits.add(fi);s.filtered[fi]++;}fi++;}
        return r;
    }
    static boolean filtered(double x,String op,double t){return switch(op){case"=="->x==t;case"!="->x!=t;case">"->x>t;case">="->x>=t;case"<"->x<t;case"<="->x<=t;default->throw new IllegalArgumentException("Unknown original filter");};}
    static double number(String raw)throws IOException {String s=raw.strip();try{if(!DECIMAL.matcher(s).matches())throw new NumberFormatException();double x=Double.parseDouble(s);if(!Double.isFinite(x))throw new NumberFormatException();return x;}catch(NumberFormatException error){throw new IOException("Malformed/nonfinite original numeric token; no atof-prefix/zero repair: "+raw,error);}}
    static int integerToken(String raw)throws IOException {try{String s=raw.strip();if(!s.matches("[+-]?[0-9]+"))throw new NumberFormatException();return Integer.parseInt(s);}catch(NumberFormatException error){throw new IOException("Original int32 token would be truncated or overflow; no atoi repair: "+raw,error);}}
    static String numericAllele(String s){return switch(s){case"1"->"A";case"2"->"C";case"3"->"G";case"4"->"T";default->s;};}
    static boolean dna(String a,String b){return a.length()==1&&b.length()==1&&"ACGT".contains(a)&&"ACGT".contains(b)&&!a.equals(b);}
    static String flip(String s){return switch(s){case"A"->"T";case"C"->"G";case"G"->"C";case"T"->"A";default->"N";};}
    private static final class Lines implements AutoCloseable {
        final InputStream input;final boolean gz,windows;final GwamaWorkflowData.Bounds bounds;final long[] total;
        Lines(Path path,boolean gzipReader,boolean isWindows,GwamaWorkflowData.Bounds b,long[] counters)throws IOException {
            gz=gzipReader;windows=isWindows;bounds=b;total=counters;var in=new BufferedInputStream(Files.newInputStream(path,LinkOption.NOFOLLOW_LINKS));
            in.mark(2);int a=in.read(),c=in.read();in.reset();input=gz&&a==31&&c==139?new BufferedInputStream(new GZIPInputStream(in,65536),65536):in;
        }
        String next()throws IOException {
            var s=new StringBuilder();int c;
            while((c=input.read())!=-1){
                if((total[0]&65535)==0)check();if(++total[0]>bounds.decodedBytes())throw new IOException("Complete original decoded-byte capacity exceeded");
                if(c==26&&windows&&!gz)throw new IOException("Windows Ctrl-Z would terminate the original plain input early; no complete prefix admitted");
                if(c>126||c<32&&c!='\t'&&c!='\r'&&c!='\n')throw new GwamaWorkflowData.Unavailable("Original input profile requires printable ASCII plus TAB/CR/LF; source encoding/control bytes are not rewritten");
                if(c=='\n'){if(gz)s.append('\n');break;}s.append((char)c);
                if(s.length()>bounds.lineBytes()||gz&&s.length()>=999999)throw new IOException("Complete original line/chunk capacity exceeded; gzgets splitting is not admitted");
            }
            return c==-1&&s.isEmpty()?null:s.toString();
        }
        @Override public void close()throws IOException {input.close();}
    }
}
