/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;
import org.jlinalg.meta.GwamaMath;
import static org.jlinalg.cli.NextflowFiles.*;

/** Complete captured-source output audit; native verification does not authenticate or rerun C++. */
final class GwamaWorkflowAudit {
    private GwamaWorkflowAudit() { }
    static final List<String> ORIGINAL_FILES=List.of("original.out","original.gc.out","original.err.out","original.log.out","stdout.log","stderr.log");
    static final double RELATIVE_ENVELOPE=2e-11;
    static final String NUMERICAL_POLICY="Every printed numeric cell is checked against a complete native fit: half its printed decimal unit plus 2e-11 relative and 32 native ulps. Printed zero association tails require native zero, except explicitly recorded subnormal differences up to 64 Double.MIN_VALUE. Q-p cancellation differences up to 8e-15 are separately recorded. No value is replaced, floored or imputed. Literal source tokens and full native values remain separate.";
    record Lambdas(double overall,double male,double female) {Map<String,Object> metadata(){return Map.of("overall",overall,"male",male,"female",female);}}
    static GwamaWorkflowInputs.Plan preflight(Path root,GwamaWorkflowData.Request r,String system)throws IOException {
        var plan=GwamaWorkflowInputs.read(root,r,system);if(plan.markers().isEmpty())throw new IOException("Complete original GWAMA cohort has no contributing marker; no result admitted");return plan;
    }
    static Map<String,Object> audit(Path root,GwamaWorkflowData.Request r,boolean create)throws Exception {
        var binding=GwamaWorkflowRuntime.binding(root.resolve("runtime-binding.json"),false);String system=text(binding.get("system"));
        var plan=preflight(root,r,system);var inputPins=GwamaWorkflowData.inputPins(root,r);Path worker=root.resolve("source/worker");
        var sourcePins=new TreeMap<String,Pin>();for(String name:ORIGINAL_FILES)sourcePins.put(name,pin(worker.resolve(name),r.bounds().memberBytes(),()->{}));
        var source=object(json(root.resolve("SOURCE-EXECUTION.json"),4_194_304));
        keys(source,"schema_version","status","profile","system","binary","cohorts","edition","original_source_patched","author_recipe_reproduced");integer(source.get("schema_version"),1,1);
        require("COMPLETE_ORIGINAL_GWAMA_COHORT".equals(source.get("status"))&&GwamaWorkflowRuntime.PROFILE.equals(source.get("profile"))&&system.equals(source.get("system"))&&"2.2.2".equals(source.get("edition")),"Original GWAMA source-execution scope differs");
        require(Boolean.FALSE.equals(source.get("original_source_patched"))&&Boolean.FALSE.equals(source.get("author_recipe_reproduced")),"Source patch/author recipe scope differs");
        integer(source.get("cohorts"),r.cohorts().size(),r.cohorts().size());GwamaWorkflowRuntime.same(binding.get("binary"),source.get("binary"),"Original GWAMA executable identity differs");
        var process=object(json(root.resolve("source/PROCESS.json"),4_194_304));integer(process.get("process_exit_code"),0,0);
        integer(process.get("worker_elapsed_millis"),0,1000L*r.bounds().timeout());require(!process.containsKey("cleanup_error"),"Original worker cleanup was unsuccessful");
        for(Object raw:list(process.get("owned_processes")))require(Boolean.FALSE.equals(object(raw).get("same_identity_alive")),"An owned original worker/observed child remains live");
        GwamaWorkflowRuntime.same(GwamaWorkflowData.arguments(r,Path.of(text(binding.get("executable")))),process.get("command"),"Complete original GWAMA command differs");
        if(create)Files.createDirectory(root.resolve("native"));var budget=new Budget(root,r);
        try(var census=new Sink(root.resolve("native/input-census.json"),r,create,budget)){
            var c=new LinkedHashMap<String,Object>();c.put("cohorts",plan.studies().stream().map(GwamaWorkflowInputs.Study::metadata).toList());c.put("all_cohort_rows",plan.allRows());c.put("decoded_bytes",plan.decodedBytes());
            c.put("retained_marker_union",plan.markers().size());c.put("map_data_rows",plan.mapRows());c.put("map_ignored_rows",plan.ignoredMapRows());c.put("map_first_physical_line_ignored",r.markerMap()!=null);
            c.put("scope","Complete explicit cohort and original-reader census; labels are positional metadata, not overlap correction or an inferred author cohort. The original map reader ignores its first physical line.");census.add(c);
        }
        try(var rows=new Sink(root.resolve("native/contributions.jsonl"),r,create,budget)){
            for(var study:plan.studies())for(var row:study.rows)rows.add(row.metadata());
        }
        long[] diagnostics=diagnostics(worker.resolve("original.err.out"),root,r,plan,system,create,budget);
        stdout(worker.resolve("stdout.log"),r,plan,system);
        try(var lines=new Text(worker.resolve("stderr.log"),r,system,false)){require(lines.next()==null,"Original GWAMA wrote stderr; inspect the raw trace; no result admitted");}
        try(var lines=new Text(worker.resolve("original.log.out"),r,system,false)){
            require("Running GWAMA 2.1".equals(lines.next()),"Literal original stale2.1 analysis-log label differs");String line,last="";while((line=lines.next())!=null)last=line;require("Analysis finished.".equals(last),"Original complete analysis log has no terminal marker");
        }
        var lambdas=lambdas(plan,r);gc(worker.resolve("original.gc.out"),r,plan,system);
        long comparisons=0,sourceRows=0,contributions=0;var header=header(r);
        try(var lines=new Text(worker.resolve("original.out"),r,system,false);var table=new Sink(root.resolve("native/variants.jsonl"),r,create,budget)){
            require(String.join("\t",header).equals(lines.next()),"Original GWAMA positional header differs");
            for(var marker:plan.markers().values()){
                String line=lines.next();require(line!=null,"Original GWAMA omitted a retained marker; no prefix admitted");String[] cells=line.split("\t",-1);require(cells.length==header.size(),"Original GWAMA table width differs");
                var expected=expected(marker,plan,r,lambdas);var literal=new LinkedHashMap<String,Object>();var checks=new LinkedHashMap<String,Object>();
                for(int i=0;i<cells.length;i++){
                    String field=header.get(i);Object value=expected.get(field);literal.put(field,cells[i]);
                    if(value instanceof Double d){checks.put(field,comparison(cells[i],d,field));comparisons++;}
                    else if(field.equals("effects")){checks.put(field,directions(cells[i],marker,plan,r));}
                    else {require(cells[i].equals(String.valueOf(value)),"Original GWAMA identity/integer differs for "+marker.id+" field "+field);checks.put(field,"EXACT");}
                }
                var nativeValues=new LinkedHashMap<String,Object>();for(var e:expected.entrySet())nativeValues.put(e.getKey(),e.getValue() instanceof Double d?finiteOrClass(d):e.getValue());
                table.add(Map.of("row_index",sourceRows,"source_tokens",literal,"native_expected_values",nativeValues,"comparisons",checks,"original_reexecuted_by_native_verify",false));sourceRows++;contributions+=marker.rows.size();
            }
            require(lines.next()==null,"Original GWAMA has extra/unaccounted markers");
        }
        require(contributions==plan.studies().stream().mapToLong(s->s.accepted).sum(),"Complete source contribution total differs");
        var summary=new LinkedHashMap<String,Object>();summary.put("complete_cohorts",plan.studies().size());summary.put("complete_input_rows",plan.allRows());summary.put("retained_variants",sourceRows);summary.put("accepted_contributions",contributions);
        summary.put("numeric_cells_compared",comparisons);summary.put("source_error_groups",diagnostics[0]);summary.put("source_warning_groups",diagnostics[1]);summary.put("diagnostic_policy",r.diagnostics());summary.put("output_genomic_control_lambdas",lambdas.metadata());
        summary.put("numerical_policy",NUMERICAL_POLICY);summary.put("stratum_output_gc_median","Original odd index n/2-1; original even indices (n-1)/2-1 and (n-1)/2. Fewer than3 markers is undefined and fails.");
        summary.put("original_reexecuted_by_native_verify",false);summary.put("author_recipe_reproduced",false);
        try(var result=new Sink(root.resolve("native/SUMMARY.json"),r,create,budget)){result.add(summary);}
        for(var e:sourcePins.entrySet())require(e.getValue().equals(pin(worker.resolve(e.getKey()),r.bounds().memberBytes(),()->{})),"Original GWAMA output changed during audit");
        GwamaWorkflowRuntime.same(inputPins,GwamaWorkflowData.inputPins(root,r),"Complete GWAMA input set changed during audit");budget.check(true);return summary;
    }
    private static long[] diagnostics(Path file,Path root,GwamaWorkflowData.Request r,GwamaWorkflowInputs.Plan plan,String system,boolean create,Budget budget)throws IOException {
        String prior="";long sequence=0,errors=0,warnings=0,ordinal=0;var pattern=Pattern.compile("([EW])([0-9]{9}) (.*)");
        try(var lines=new Text(file,r,system,false);var output=new Sink(root.resolve("native/diagnostics.jsonl"),r,create,budget)){
            String line;while((line=lines.next())!=null){var match=pattern.matcher(line);require(match.matches(),"Unrecognized original GWAMA diagnostic line");String code=match.group(1)+match.group(2);
                if(!code.equals(prior)){require(Long.parseLong(match.group(2))==++sequence,"Original diagnostic ordering/code sequence differs");if(code.startsWith("E"))errors++;else warnings++;prior=code;}
                output.add(Map.of("line_index",ordinal++,"code",code,"severity",code.startsWith("E")?"SOURCE_ERROR":"SOURCE_WARNING","literal_line",line));
            }
        }
        long expected=plan.studies().stream().mapToLong(s->s.wrongAlleles+s.effectProblems+s.metadataErrors).sum();require(errors==expected,"Original error groups differ from the complete native row/contribution census");
        if(errors>0&&r.diagnostics().equals("reject-source-errors"))throw new IOException("Original GWAMA reported "+errors+" error groups; inspect every original diagnostic and row ledger. Correct inputs or explicitly choose retain-source-decisions in a NEW request; no completed result admitted");
        return new long[]{errors,warnings};
    }
    private static void stdout(Path file,GwamaWorkflowData.Request r,GwamaWorkflowInputs.Plan plan,String system)throws IOException {
        var markers=Pattern.compile("Marker count: ([0-9]+) Markers passing sanity check \\(and filters\\): ([0-9]+)");
        var alleles=Pattern.compile("Strand problems: ([0-9]+) Wrong alleles: ([0-9]+)");var effects=Pattern.compile("Effect problems: ([0-9]+) Multiple occurances: ([0-9]+)");
        var filter=Pattern.compile("FILTER (\\S+) (\\S+) (\\S+) :([0-9]+)");int index=-1,stage=0,filters=0;boolean done=false;
        try(var lines=new Text(file,r,system,true)){String line;while((line=lines.next())!=null){
            if(line.startsWith("Reading file: ")){
                if(index>=0)require(stage==3&&filters==list(r.options().get("filters")).size(),"Original cohort counter/filter block is incomplete");index++;stage=0;filters=0;
                require(index<r.cohorts().size()&&line.equals("Reading file: ../../inputs/"+GwamaWorkflowData.name(index,r.cohorts().get(index))),"Original cohort identity/order differs");
            }else if(line.startsWith("Gender status: ")){require(index>=0&&GwamaWorkflowData.flag(r,"sex_analysis")&&line.equals("Gender status: "+r.cohorts().get(index).sex()),"Original cohort sex differs");
            }else if(line.startsWith("Marker count:")){var m=markers.matcher(line);require(index>=0&&stage==0&&m.matches(),"Original marker counter block differs");var s=plan.studies().get(index);require(Long.parseLong(m.group(1))==s.rows.size()&&Long.parseLong(m.group(2))==s.accepted,"Original complete row/contribution count differs");stage=1;
            }else if(line.startsWith("Strand problems:")){var m=alleles.matcher(line);require(index>=0&&stage==1&&m.matches(),"Original allele counter block differs");var s=plan.studies().get(index);require(Long.parseLong(m.group(1))==s.strandProblems&&Long.parseLong(m.group(2))==s.wrongAlleles,"Original strand/allele counts differ");stage=2;
            }else if(line.startsWith("Effect problems:")){var m=effects.matcher(line);require(index>=0&&stage==2&&m.matches(),"Original effect counter block differs");var s=plan.studies().get(index);require(Long.parseLong(m.group(1))==s.effectProblems&&Long.parseLong(m.group(2))==s.multiple,"Original effect/duplicate counts differ");stage=3;
            }else if(line.startsWith("FILTER ")){var m=filter.matcher(line);var fs=list(r.options().get("filters"));require(index>=0&&stage==3&&filters<fs.size()&&m.matches(),"Original filter counter block differs");var f=object(fs.get(filters));
                require(m.group(1).equals(f.get("column"))&&m.group(2).equals(f.get("operator"))&&Long.parseLong(m.group(4))==plan.studies().get(index).filtered[filters],"Original exclusion-filter identity/count differs");
                significant(m.group(3),GwamaWorkflowData.numeric(f.get("value")),6);filters++;
            }else if(line.equals("GWAMA program finished current job successfully!"))done=true;
        }}
        require(index==r.cohorts().size()-1&&stage==3&&filters==list(r.options().get("filters")).size()&&done,"Original complete cohort population/success counters are missing");
    }
    static Lambdas lambdas(GwamaWorkflowInputs.Plan plan,GwamaWorkflowData.Request r)throws IOException {
        if(!GwamaWorkflowData.flag(r,"output_genomic_control"))return new Lambdas(1,1,1);
        var all=new ArrayList<Double>();var male=new ArrayList<Double>();var female=new ArrayList<Double>();
        for(var marker:plan.markers().values()){
            for(String sex:List.of("ALL","M","F")){var fit=fit(marker,plan,GwamaMath.Model.FIXED_EFFECT,sex,1);if(fit==null)continue;double statistic=(fit.beta()*fit.beta())/(fit.standardError()*fit.standardError());require(Double.isFinite(statistic),"Original output-GC statistic overflow");
                (sex.equals("ALL")?all:sex.equals("M")?male:female).add(statistic);}
        }
        boolean sex=GwamaWorkflowData.flag(r,"sex_analysis");return new Lambdas(GwamaWorkflowInputs.medianLambda(all,true),sex?GwamaWorkflowInputs.stratumOutputLambda(male):1,sex?GwamaWorkflowInputs.stratumOutputLambda(female):1);
    }
    private static void gc(Path file,GwamaWorkflowData.Request r,GwamaWorkflowInputs.Plan plan,String system)throws IOException {
        try(var lines=new Text(file,r,system,false)){
            require("Cohort\tdirectly_genotyped_markers_lambda\t\tdirectly_genotyped_markers_count\timputed_markers_lambda\timputed_markers_count".equals(lines.next()),"Original GC positional header/empty column differs");
            if(GwamaWorkflowData.flag(r,"input_genomic_control"))for(var s:plan.studies())if(s.gcInitialized){String line=lines.next();require(line!=null,"Original cohort GC row missing");String[] c=line.split("\t",-1);require(c.length==5&&c[0].equals("../../inputs/"+GwamaWorkflowData.name(s.index,r.cohorts().get(s.index))),"Original GC cohort identity/width differs");
                comparison(c[1],s.directLambda,"input_direct_lambda");comparison(c[3],s.imputedLambda,"input_imputed_lambda");require(c[2].equals(String.valueOf(s.directCount))&&c[4].equals(String.valueOf(s.imputedCount)),"Original complete input-GC counts differ");}
            require(lines.next()==null,"Original GC file has extra/unaccounted cohort rows");
        }
    }
    static List<String> header(GwamaWorkflowData.Request r){
        var h=new ArrayList<String>();if(r.markerMap()!=null)h.addAll(List.of("chromosome","position"));h.addAll(List.of("rs_number","reference_allele","other_allele","eaf"));
        h.addAll(GwamaWorkflowData.flag(r,"quantitative")?List.of("beta","se","beta_95L","beta_95U"):List.of("OR","OR_se","OR_95L","OR_95U"));
        h.addAll(List.of("z","p-value","_-log10_p-value","q_statistic","q_p-value","i2","n_studies","n_samples","effects"));
        if(GwamaWorkflowData.flag(r,"sex_analysis")){for(String prefix:List.of("male_","female_")){
            h.add(prefix+"eaf");for(String field:GwamaWorkflowData.flag(r,"quantitative")?List.of("beta","se","beta_95L","beta_95U"):List.of("OR","OR_se","OR_95L","OR_95U"))h.add(prefix+field);
            for(String field:List.of("z","p-value","n_studies","n_samples"))h.add(prefix+field);}
            h.addAll(List.of("gender_differentiated_p-value","gender_heterogeneity_p-value"));}
        return List.copyOf(h);
    }
    private static Map<String,Object> expected(GwamaWorkflowInputs.Marker m,GwamaWorkflowInputs.Plan plan,GwamaWorkflowData.Request r,Lambdas lambda)throws IOException {
        var model=GwamaWorkflowData.flag(r,"random_effect")?GwamaMath.Model.DERSIMONIAN_LAIRD:GwamaMath.Model.FIXED_EFFECT;
        var fit=fit(m,plan,model,"ALL",lambda.overall());require(fit!=null,"Retained marker has no complete contributing population");var out=new LinkedHashMap<String,Object>();
        if(r.markerMap()!=null){out.put("chromosome",m.chromosome);out.put("position",m.position);}out.put("rs_number",m.id);out.put("reference_allele",m.ea);out.put("other_allele",m.nea);out.put("eaf",m.eaf>0?m.eaf:-9.0);
        fitFields(out,"",fit,r);out.put("_-log10_p-value",fit.negativeLog10P());out.put("q_statistic",fit.q());out.put("q_p-value",fit.qPValue());out.put("i2",fit.iSquared());out.put("n_studies",fit.studies());out.put("n_samples",m.nKnown?m.n:-9);out.put("effects","");
        if(GwamaWorkflowData.flag(r,"sex_analysis")){
            var male=fit(m,plan,model,"M",lambda.male());var female=fit(m,plan,model,"F",lambda.female());
            for(String sex:List.of("M","F")){String prefix=sex.equals("M")?"male_":"female_";var f=sex.equals("M")?male:female;
                if(f==null){for(String name:header(r))if(name.startsWith(prefix))out.put(name,-9);}
                else{double eaf=sex.equals("M")?m.maleEaf:m.femaleEaf;out.put(prefix+"eaf",eaf>0?eaf:-9.0);fitFields(out,prefix,f,r);out.put(prefix+"n_studies",f.studies());out.put(prefix+"n_samples",m.nKnown?(sex.equals("M")?m.maleN:m.femaleN):-9);}
            }
            double differentiated=-9,heterogeneity=-9;
            if(male!=null&&female!=null){double sum=statistic(male,lambda.male())+statistic(female,lambda.female());differentiated=sum<=0?1:Math.exp(-sum/2);heterogeneity=legacyTail(Math.abs(sum-statistic(fit,lambda.overall())));require(Double.isFinite(differentiated)&&Double.isFinite(heterogeneity),"Original gender statistic is numerically undefined; no result admitted");}
            out.put("gender_differentiated_p-value",differentiated);out.put("gender_heterogeneity_p-value",heterogeneity);
        }
        return out;
    }
    private static void fitFields(Map<String,Object> out,String prefix,GwamaMath.Result f,GwamaWorkflowData.Request r){
        boolean qt=GwamaWorkflowData.flag(r,"quantitative");out.put(prefix+(qt?"beta":"OR"),qt?f.beta():f.oddsRatio());out.put(prefix+(qt?"se":"OR_se"),qt?f.standardError():f.oddsRatioStandardError());
        out.put(prefix+(qt?"beta_95L":"OR_95L"),qt?f.lower95Beta():f.lower95OddsRatio());out.put(prefix+(qt?"beta_95U":"OR_95U"),qt?f.upper95Beta():f.upper95OddsRatio());out.put(prefix+"z",f.z());out.put(prefix+"p-value",f.pValue());
    }
    private static GwamaMath.Result fit(GwamaWorkflowInputs.Marker marker,GwamaWorkflowInputs.Plan plan,GwamaMath.Model model,String sex,double lambda)throws IOException {
        var rows=marker.rows.stream().filter(row->sex.equals("ALL")||sex.equals(plan.studies().get(row.study).sex)).toList();if(rows.isEmpty())return null;
        double[] b=new double[rows.size()],se=new double[rows.size()];for(int i=0;i<b.length;i++){b[i]=rows.get(i).alignedBeta;se[i]=rows.get(i).adjustedSe;}
        try{return GwamaMath.fit(b,se,model,lambda);}catch(IllegalArgumentException|ArithmeticException error){throw new IOException("Complete native GWAMA fit failed for "+marker.id+" stratum "+sex+"; no study prefix admitted",error);}
    }
    private static double statistic(GwamaMath.Result fit,double lambda){double z=lambda>1?fit.beta()/(fit.standardError()*Math.sqrt(lambda)):fit.z();return z*z;}
    static double legacyTail(double statistic){
        if(statistic<=0)return 1;double z=Math.sqrt(statistic);if(z>120)return 0;double t=1/(1+0.33267*z);
        return 2*(0.39894228*Math.exp(-0.5*(z*z))*t*(0.4361836+t*(0.937298*t-0.1201676)));
    }
    private static Map<String,Object> directions(String printed,GwamaWorkflowInputs.Marker m,GwamaWorkflowInputs.Plan plan,GwamaWorkflowData.Request r)throws IOException {
        require(printed.length()==plan.studies().size(),"Original direction population width differs");char[] expected=new char[printed.length()];Arrays.fill(expected,'?');var boundary=new ArrayList<Integer>();double threshold=GwamaWorkflowData.numeric(r.options().get("direction_p_threshold"));
        for(var row:m.rows){double p=legacyTail(Math.abs(row.alignedBeta*row.alignedBeta*(1/(row.adjustedSe*row.adjustedSe))));char sign=row.alignedBeta>0?'+':row.alignedBeta<0?'-':'0';if(p<=threshold)expected[row.study]=sign;
            if(printed.charAt(row.study)!=expected[row.study]&&Math.abs(p-threshold)<=RELATIVE_ENVELOPE*Math.max(Math.abs(p),Math.abs(threshold))+64*Double.MIN_VALUE&&(printed.charAt(row.study)=='?'||printed.charAt(row.study)==sign))boundary.add(row.study);
            else require(printed.charAt(row.study)==expected[row.study],"Original contributor direction differs");}
        for(int i=0;i<expected.length;i++)if(expected[i]=='?'&&!boundary.contains(i))require(printed.charAt(i)=='?',"Original direction reports an absent/nonsignificant contribution");
        return Map.of("native_projection",new String(expected),"source_tail_boundary_differences",boundary,"missing_or_nonsignificant_source_symbol","?");
    }
    static Object finiteOrClass(double value){return Double.isFinite(value)?value:Double.isNaN(value)?"NaN":value>0?"+Infinity":"-Infinity";}
    static Map<String,Object> comparison(String token,double expected,String field)throws IOException {
        double actual=printed(token);String status="PASS_PRINTED_PRECISION";double tolerance=0;
        if(!Double.isFinite(expected)){require(Double.isNaN(expected)?Double.isNaN(actual):actual==expected,"Original nonfinite classification differs for "+field);status="PASS_IEEE_CLASSIFICATION";}
        else{require(Double.isFinite(actual),"Unexpected original nonfinite value for "+field);
            if(field.contains("p-value")&&!field.equals("_-log10_p-value")&&actual==0){
                if(expected==0)status="PASS_EXACT_ZERO_TAIL";
                else if(field.equals("q_p-value")&&Math.abs(expected)<=8e-15){tolerance=8e-15;status="RETAINED_Q_TAIL_CANCELLATION_DIFFERENCE";}
                else{require(Math.abs(expected)<=64*Double.MIN_VALUE,"Original zero tail differs; no floor or zero substitution");tolerance=64*Double.MIN_VALUE;status="RETAINED_SUBNORMAL_TAIL_DIFFERENCE";}
            }else{try{tolerance=0.5000001*new BigDecimal(token).ulp().doubleValue()+RELATIVE_ENVELOPE*Math.abs(expected)+32*Math.ulp(expected);}catch(NumberFormatException e){throw new IOException("Malformed original numeric token",e);}
                if(Math.abs(actual-expected)>tolerance&&field.equals("q_p-value")&&Math.abs(actual-expected)<=8e-15){tolerance=8e-15;status="RETAINED_Q_TAIL_CANCELLATION_DIFFERENCE";}
                require(Math.abs(actual-expected)<=tolerance,"Original numeric value differs for "+field+": source="+token+" native="+expected+" tolerance="+tolerance);}
        }
        return Map.of("status",status,"absolute_tolerance",tolerance,"source_value",finiteOrClass(actual),"source_ieee_class",Double.isFinite(actual)?"FINITE":Double.isNaN(actual)?"NaN":actual>0?"+Infinity":"-Infinity");
    }
    private static double printed(String token)throws IOException {
        return switch(token.toLowerCase(Locale.ROOT)){case "nan","-nan","+nan"->Double.NaN;case "inf","+inf"->Double.POSITIVE_INFINITY;case "-inf"->Double.NEGATIVE_INFINITY;default->GwamaWorkflowInputs.number(token);};
    }
    private static void significant(String token,double expected,int digits)throws IOException {double actual=GwamaWorkflowInputs.number(token);double unit=expected==0?0:Math.pow(10,Math.floor(Math.log10(Math.abs(expected)))-digits+1);require(Math.abs(actual-expected)<=0.500001*unit+Math.abs(expected)*RELATIVE_ENVELOPE,"Original printed option/GC value differs");}
    private static void require(boolean condition,String message)throws IOException {if(!condition)throw new IOException(message);}
    private static final class Budget {
        final Path root;final GwamaWorkflowData.Request request;long rows,bytes,last;
        Budget(Path root,GwamaWorkflowData.Request r){this.root=root;request=r;}
        void add(int n)throws IOException {rows=Math.addExact(rows,1);bytes=Math.addExact(bytes,n);require(rows<=request.bounds().outputRows()&&bytes<=request.bounds().outputBytes(),"Complete native output row/byte capacity exceeded; no prefix admitted");check(false);}
        void check(boolean force)throws IOException {if(Thread.currentThread().isInterrupted())throw new InterruptedIOException("GWAMA complete audit interrupted; no prefix admitted");if(force||System.nanoTime()-last>1_000_000_000L){last=System.nanoTime();ScenicWorkflowProcess.footprint(root,request.bounds().process());}}
    }
    private static final class Sink implements AutoCloseable {
        final OutputStream out;final InputStream in;final GwamaWorkflowData.Request request;final Budget budget;long bytes;
        Sink(Path path,GwamaWorkflowData.Request r,boolean create,Budget b)throws IOException {request=r;budget=b;out=create?new BufferedOutputStream(Files.newOutputStream(path,StandardOpenOption.CREATE_NEW)):null;in=create?null:new BufferedInputStream(Files.newInputStream(path,LinkOption.NOFOLLOW_LINKS));}
        void add(Object value)throws IOException {byte[] raw=(NextflowJson.json(value)+"\n").getBytes(StandardCharsets.UTF_8);bytes=Math.addExact(bytes,raw.length);require(bytes<=request.bounds().memberBytes(),"Complete native member byte capacity exceeded");budget.add(raw.length);
            if(out!=null)out.write(raw);else for(byte b:raw)require(in.read()==(b&255),"Native GWAMA table semantic value differs");}
        @Override public void close()throws IOException {if(out!=null)out.close();if(in!=null)try{require(in.read()==-1,"Native GWAMA table has extra bytes/rows");}finally{in.close();}}
    }
    private static final class Text implements AutoCloseable {
        final InputStream input;final boolean cr,windows;final int maximum;
        Text(Path path,GwamaWorkflowData.Request r,String system,boolean splitCr)throws IOException {pin(path,r.bounds().memberBytes(),()->{});input=new BufferedInputStream(Files.newInputStream(path,LinkOption.NOFOLLOW_LINKS));cr=splitCr;windows=system.equals("Windows");maximum=r.bounds().lineBytes();}
        String next()throws IOException {var line=new StringBuilder();int c;while((c=input.read())!=-1){if(c=='\n'||cr&&c=='\r')break;require(c==9||c==13||c>=32&&c<=126,"Unexpected original output encoding/control byte");line.append((char)c);require(line.length()<=maximum,"Complete original output line capacity exceeded");}
            if(c==-1&&line.isEmpty())return null;if(windows&&!line.isEmpty()&&line.charAt(line.length()-1)=='\r')line.setLength(line.length()-1);return line.toString();}
        @Override public void close()throws IOException {input.close();}
    }
}
