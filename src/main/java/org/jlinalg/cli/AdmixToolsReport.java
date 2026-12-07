/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;

/** Read only the scientific sections of the original report; keep its text and numerical precision. */
final class AdmixToolsReport {
    private AdmixToolsReport() {}
    private static final Pattern RANK=Pattern.compile("f4rank:\\s*(\\d+)\\s+dof:\\s*(\\S+)\\s+chisq:\\s*(\\S+)\\s+tail:\\s*(\\S+)\\s+dofdiff:\\s*(\\S+)\\s+chisqdiff:\\s*(\\S+)\\s+taildiff:\\s*(\\S+).*");
    private static final Pattern GRAPH=Pattern.compile("final score:\\s*(\\S+)\\s+dof:\\s*(\\S+)\\s+nominal p-val\\s+(\\S+).*");
    private static double number(String raw) throws IOException {
        String s=raw.toLowerCase(Locale.ROOT);
        if(Set.of("nan","+nan","-nan").contains(s))return Double.NaN;
        if(Set.of("inf","+inf","infinity","+infinity").contains(s))return Double.POSITIVE_INFINITY;
        if(Set.of("-inf","-infinity").contains(s))return Double.NEGATIVE_INFINITY;
        try{return Double.parseDouble(raw);}catch(NumberFormatException e){throw new IOException("Malformed numeric value in original report: "+raw);}
    }
    private static void row(BufferedWriter out,String... fields) throws IOException {
        out.write(String.join("\t",fields));out.newLine();
    }
    private static boolean finite(String... fields) throws IOException {
        boolean ok=true;for(String s:fields) if(!Double.isFinite(number(s)))ok=false;
        return ok;
    }
    private static String[] tail(String line,String prefix) {return line.substring(prefix.length()).trim().split("\\s+");}

    static boolean complete(String line,String program) {
        return line.startsWith("##end of "+program) || line.startsWith("## end of "+program) || line.equals("## end of run");
    }

    static Map<String,Object> verify(AdmixToolsMethod m,Path log,Path work,Map<String,String> params,
                                     List<List<String>> groups,List<String> warnings) throws IOException {
        return verify(m,log,work,params,groups,warnings,Map.of());
    }

    static Map<String,Object> verify(AdmixToolsMethod m,Path log,Path work,Map<String,String> params,
                                     List<List<String>> groups,List<String> warnings,Map<List<String>,Long> auditedCounts) throws IOException {
        boolean d=m==AdmixToolsMethod.DSTAT, three=m==AdmixToolsMethod.THREE;
        boolean printsd="YES".equals(params.get("printsd")),sizes=!"NO".equals(params.get("printssize"));
        boolean program=false,done=false;
        long rows=0,usable=0,noData=0,warn=0,clipped=0;
        String[] coefs=null,errors=null;
        Map<List<String>,Integer> requested=new HashMap<>();
        if(d||three)for(var g:groups)requested.merge(g,1,Integer::sum);
        try(var input=Files.newBufferedReader(log,StandardCharsets.ISO_8859_1);
            var table=Files.newBufferedWriter(work.resolve("results.tsv"))) {
            if(d) {
                var names=new ArrayList<>(List.of("population1","population2","population3","population4","YES".equals(params.get("f4mode"))?"f4":"D"));
                if(printsd)names.add("standard_error");names.add("Z");
                if(sizes)names.addAll(List.of("pattern1_count","pattern2_count","SNPs"));
                row(table,names.toArray(String[]::new));
            } else if(three) row(table,"source1","source2","target","f3","standard_error","Z","SNPs");
            else if(m.isRankTest()) row(table,"f4rank","dof","chisq","tail","dofdiff","chisqdiff","taildiff");
            else row(table,"final_score","dof","nominal_p");
            for(String raw;(raw=input.readLine())!=null;) {
                String line=raw.strip();String lower=line.toLowerCase(Locale.ROOT);
                if(line.startsWith("## "+m.program+" version:"))program=true;
                if(complete(line,m.program))done=true;
                if(lower.contains("warning") || lower.startsWith("fatal"))warn++;
                if((d||three) && lower.startsWith("no data")) {noData++;continue;}
                if((d||three) && line.startsWith("result:")) {
                    String[] fields=tail(line,"result:");
                    int n=d?4:3;
                    int expected=three?7:4+2+(printsd?1:0)+(sizes?3:0);
                    if(fields.length!=expected) throw new IOException("Unexpected "+m.program+" result layout. The complete upstream line is in runtime.log");
                    var key=List.copyOf(Arrays.asList(fields).subList(0,n));
                    Integer count=requested.get(key);
                    if(count==null || count<1)throw new IOException("Unexpected or duplicated population row in original results: "+key);
                    requested.put(key,count-1);
                    boolean ok=finite(Arrays.copyOfRange(fields,n,fields.length));
                    // The old C programs can print a numerical placeholder even when zero SNPs were used.
                    boolean noSupport=(three || sizes) && number(fields[fields.length-1])<=0;
                    if(d && !sizes && Long.valueOf(0).equals(auditedCounts.get(key)))noSupport=true;
                    if(noSupport) {
                        ok=false;
                        if(d)warnings.add("Unreportable qpDstat quartet "+String.join(" ",key)+
                                ". The original returned zero usable SNPs. Its printed placeholders provide no evidence of a zero effect.");
                    }
                    if(!ok)noData++;else usable++;
                    int z=d?5+(printsd?1:0):5;
                    if(d && Math.abs(number(fields[z]))==100.0)clipped++;
                    row(table,fields);rows++;
                } else if(m.isRankTest() && line.startsWith("f4rank:")) {
                    var hit=RANK.matcher(line);
                    if(!hit.matches())throw new IOException("Malformed f4 rank-test result");
                    String[] fields=new String[7];for(int i=0;i<fields.length;i++)fields[i]=hit.group(i+1);
                    // The difference test can be undefined at the first rank. Preserve its original value.
                    finite(fields);if(finite(fields[0],fields[1],fields[2],fields[3]))usable++;else noData++;
                    row(table,fields);rows++;
                } else if(m==AdmixToolsMethod.ADM && line.startsWith("best coefficients:"))coefs=tail(line,"best coefficients:");
                else if(m==AdmixToolsMethod.ADM && line.startsWith("std. errors:"))errors=tail(line,"std. errors:");
                else if(m==AdmixToolsMethod.GRAPH && line.startsWith("final score:")) {
                    var g=GRAPH.matcher(line);if(!g.matches())throw new IOException("Malformed upstream graph-fit score");
                    if(finite(g.group(1),g.group(2)))usable++;
                    if(!finite(g.group(3)))noData++;
                    row(table,g.group(1),g.group(2),g.group(3));rows++;
                }
            }
        }
        if(!program || !done || usable==0)throw new IOException("No completed, reportable "+m.program+" analysis. Inspect the original runtime.log and runtime.stderr");
        int missing=requested.values().stream().mapToInt(Integer::intValue).sum();
        if(missing>0)warnings.add("The original returned no result for "+missing+" requested population rows. Inspect the complete report and original input list.");
        if(noData>0)warnings.add("The original reported "+noData+" missing or nonfinite statistical rows/fields. Their original values are retained for inspection.");
        if(warn>0)warnings.add("The original emitted "+warn+" warning lines. Consult report.txt.");
        if(clipped>0)warnings.add("The original bounded the displayed qpDstat Z statistic at ±100 on "+clipped+" rows.");
        if(m==AdmixToolsMethod.ADM) {
            if(coefs==null || errors==null || coefs.length!=groups.size()-1 || errors.length!=coefs.length)
                throw new IOException("Incomplete qpAdm coefficient or standard-error vector for the requested source populations");
            boolean outside=false,unknown=false;
            try(var result=Files.newBufferedWriter(work.resolve("coefficients.tsv"))) {
                row(result,"target","source","coefficient","standard_error");
                for(int i=0;i<coefs.length;i++) {
                    double c=number(coefs[i]),se=number(errors[i]);
                    if(!Double.isFinite(c)||!Double.isFinite(se))unknown=true;
                    if(c<0 || c>1)outside=true;
                    row(result,groups.get(0).get(0),groups.get(i+1).get(0),coefs[i],errors[i]);
                }
            }
            if(unknown)warnings.add("The original qpAdm returned a nonfinite mixture coefficient or standard error. Treat the corresponding estimate as unreportable.");
            if(outside)warnings.add("The original qpAdm returned a coefficient outside [0,1]. The reported fit has infeasible mixture weights.");
        }
        if(m==AdmixToolsMethod.GRAPH) for(String name:List.of("graph.txt","graph.dot")) {
            Path p=work.resolve(name);
            if(!Files.isRegularFile(p,LinkOption.NOFOLLOW_LINKS)||Files.size(p)==0) throw new IOException("Missing fitted graph output "+name);
        }
        return Map.of("scientific_rows",rows,"rows_with_reportable_primary_statistic",usable,"omitted_input_rows",missing,
                "nonfinite_or_no_data",noData,"source_warning_lines",warn);
    }
}
