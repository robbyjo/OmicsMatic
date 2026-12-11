/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import com.google.gson.GsonBuilder;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** P096 human temporal-cortex marker panels, independent validation tests and nucleus counts. */
final class NSForestStudy {
    static final String HELP = "nsforest study --markers SUPP_DATA5.xlsx --counts SUPP_DATA7.xlsx --out NEW "
            + "[--binary-markers SUPP_DATA8.xlsx] [--compare-pediatric NSForest_markers.csv] [--compare-adult NSForest_markers.csv]";
    private static final Gson JSON = new GsonBuilder().setPrettyPrinting().create();
    private static final List<String> AGES = List.of("pediatric","adult");
    private static final List<String> CATEGORIES = List.of("shared","pediatric_specific","adult_specific");
    private static final List<String> OUTPUTS = List.of("minimal_markers.tsv","subtype_scores.tsv","reference_marker_tests.tsv",
            "published_counts.tsv","binary_markers.tsv","comparison.tsv","summary.json");
    private record Pair(String age,String subtype,String gene) {}
    private record Group(String age,String subtype) {}
    private record Marker(int row,List<String> values) {}
    private final Map<Pair,Marker> markers = new LinkedHashMap<>();
    private final Map<String,List<String>> counts = new LinkedHashMap<>();
    private final List<List<String>> tests = new ArrayList<>();
    private final List<String> warnings = new ArrayList<>();

    private NSForestStudy() {}
    static int run(String[] args,PrintStream stdout,PrintStream stderr) {
        if(Arrays.asList(args).contains("--help")) { stdout.println(HELP);return 0; }
        try {
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("markers","counts","out","binary-markers","compare-pediatric","compare-adult"));
            var dest=Path.of(FollowupSupport.required(opts,"out"));
            int[] exit={0};
            FollowupSupport.transaction(opts,"nsforest-study",(stage,manifest)->{
                var study=new NSForestStudy();
                try {
                    study.readMarkers(input(opts,"markers"));
                    study.readCounts(input(opts,"counts"));
                    var summary=study.writeStudy(stage);
                    if(opts.containsKey("binary-markers")) summary.put("expanded",study.expanded(input(opts,"binary-markers"),stage));
                    var comparisons=study.compare(opts,stage);
                    if(!comparisons.isEmpty()) summary.put("comparisons",comparisons);
                    var hashes=new LinkedHashMap<String,String>();
                    for(String key:opts.keySet()) if(!key.equals("out")) hashes.put(key,FollowupSupport.hash(Path.of(opts.get(key))));
                    summary.put("input_sha256",hashes);
                    Files.writeString(stage.resolve("summary.json"),JSON.toJson(summary)+"\n");
                    study.warnings.add("P096 Methods report 4,865 nuclei per specimen. Author Script 14 comments 4,671. "
                            +"Data 7 supplies the observed per-subtype counts. Retain these source distinctions when comparing scores.");
                } catch(NoSuchFileException missing) {
                    exit[0]=3;
                    study.warnings.add("SKIP3. Missing input "+missing.getMessage()+". Restore the named public supplement or original marker CSV and rerun into a new directory.");
                } catch(IOException | IllegalArgumentException bad) {
                    exit[0]=2;
                    study.warnings.add("FAIL2. "+bad.getMessage()+". Check workbook edition, sheet headers, scores and the original CSV columns; use a new output directory.");
                }
                if(exit[0]!=0) for(String name:OUTPUTS) Files.deleteIfExists(stage.resolve(name));
                Files.writeString(stage.resolve("WARNINGS.md"),String.join("\n\n",study.warnings)+"\n");
                String status=switch(exit[0]) {case 3->"skipped";case 2->"failed";default->"completed-with-warnings";};
                manifest.put("analysis_status",status);manifest.put("warnings",study.warnings);
                Files.writeString(stage.resolve("analysis-status.json"),JSON.toJson(Map.of("status",status,"exit_code",exit[0]))+"\n");
            });
            stderr.print(Files.readString(dest.resolve("WARNINGS.md")));
            if(exit[0]==0) stdout.println("Wrote P096 temporal cortex study tables to "+dest);
            return exit[0];
        } catch(Exception bad) {
            stderr.println("FAIL2. "+bad.getMessage()+". "+HELP);return 2;
        }
    }
    private static Path input(Map<String,String> opts,String key) throws IOException {
        Path f=Path.of(FollowupSupport.required(opts,key));if(!Files.isRegularFile(f)) throw new NoSuchFileException(f.toString());return f;
    }
    private static void check(boolean ok,String message) throws IOException { if(!ok) throw new IOException(message); }
    private static String at(List<String> r,int i) { return i<r.size()?r.get(i):""; }
    private static void header(List<String> row,String sheet,String... names) throws IOException {
        for(int i=0;i<names.length;i++) check(at(row,i).equals(names[i]),"Unexpected column "+(i+1)+" in "+sheet);
    }
    private static void score(String s,String where) throws IOException {
        try { double d=Double.parseDouble(s);if(Double.isFinite(d) && d>=0 && d<=1) return; }
        catch(NumberFormatException ignored) { }
        throw new IOException("Invalid F-beta score in "+where+": "+s);
    }
    private static ArrayList<String> prefix(String key,int row,List<String> values) {
        var result=new ArrayList<>(List.of(key,Integer.toString(row)));result.addAll(values);return result;
    }
    private static void write(Path dest,String header,List<List<String>> rows) throws IOException {
        try(var out=Files.newBufferedWriter(dest)) {
            out.write(header);out.newLine();
            for(var row:rows) {
                for(var value:row) check(!value.contains("\t") && !value.contains("\r") && !value.contains("\n"),"Invalid TSV value in "+dest.getFileName());
                out.write(String.join("\t",row));out.newLine();
            }
        }
    }
    private void readMarkers(Path file) throws IOException {
        try(var book=new DeepRipeWorkbook(file)) {
            for(String age:AGES) {
                String sheet=age.equals("adult")?"Adult_minimal_markers":"Paediatric_minimal_markers";
                book.rows(sheet,(n,r)->{
                    if(n==1) { header(r,sheet,"","cell_type","feature","F-beta score","Overlap_Aevermann_Hodge",
                            age.equals("adult")?"Unique_to_adults":"Unique_to_paediatrics","non_coding","Marker_for_more_than_one_cell_type");return; }
                    if(r.stream().allMatch(String::isBlank)) return;
                    check(r.size()>=8 && !r.get(1).isBlank() && !r.get(2).isBlank(),"Missing minimal marker in "+sheet+" row "+n);
                    score(r.get(3),sheet+" row "+n);
                    for(int i=4;i<8;i++) check(Set.of("0","1").contains(r.get(i)),"Invalid source flag in "+sheet+" row "+n);
                    var pair=new Pair(age,r.get(1),r.get(2));
                    check(markers.putIfAbsent(pair,new Marker(n,List.copyOf(r.subList(0,8))))==null,"Duplicate minimal marker pair in "+sheet+": "+pair);
                });
            }
            String sheet="Aevermann_markers_in_our_data";
            book.rows(sheet,(n,r)->{
                if(n==1) { header(r,sheet,"Expected_cell_type","Aevermann et al. 2021 Marker gene","p_val","avg_log2FC","pct.1","pct.2","p_val_adj","p_adj_multiple_genes");return; }
                if(r.stream().allMatch(String::isBlank)) return;
                check(!at(r,0).isBlank() && !at(r,1).isBlank(),"Missing reference test marker at row "+n);
                var values=new ArrayList<>(List.of(Integer.toString(n)));
                for(int i=0;i<8;i++) values.add(at(r,i));tests.add(values);
            });
        }
        check(!markers.isEmpty(),"No minimal marker rows found");
    }
    private void readCounts(Path file) throws IOException {
        String sheet="Number_intersections_top_marker";
        try(var book=new DeepRipeWorkbook(file)) {
            book.rows(sheet,(n,r)->{
                if(n==1) { header(r,sheet,"","Shared","Paediatric specific","Adult specific","Total markers","combined total nuclei","total Adult","Total Paed");return; }
                if(r.stream().allMatch(String::isBlank)) return;
                check(r.size()>=8 && !r.get(0).isBlank(),"Missing Data 7 subtype/count at row "+n);
                for(int i=1;i<8;i++) check(Integer.parseInt(r.get(i))>=0,"Negative Data 7 count at row "+n);
                check(counts.putIfAbsent(r.get(0),List.copyOf(r.subList(0,8)))==null,"Duplicate Data 7 subtype "+r.get(0));
                if(Integer.parseInt(r.get(1))+Integer.parseInt(r.get(2))+Integer.parseInt(r.get(3))!=Integer.parseInt(r.get(4)) ||
                        Integer.parseInt(r.get(6))+Integer.parseInt(r.get(7))!=Integer.parseInt(r.get(5))) warnings.add("Data 7 totals disagree in row "+n+". Source values are retained.");
            });
        }
        check(!counts.isEmpty(),"No Data 7 subtypes found");
    }
    private Map<String,Object> writeStudy(Path stage) throws IOException {
        var byGroup=new LinkedHashMap<Group,List<Pair>>();
        var markerRows=new ArrayList<List<String>>();
        Map<String,Map<String,Integer>> geneUse=new LinkedHashMap<>();
        var subtypes=new LinkedHashSet<>(counts.keySet());
        for(var entry:markers.entrySet()) {
            Pair p=entry.getKey();Marker m=entry.getValue();subtypes.add(p.subtype());
            byGroup.computeIfAbsent(new Group(p.age(),p.subtype()),k->new ArrayList<>()).add(p);
            markerRows.add(prefix(p.age(),m.row(),m.values()));
            geneUse.computeIfAbsent(p.age(),key->new LinkedHashMap<>()).merge(p.gene(),1,Integer::sum);
        }
        var summary=new LinkedHashMap<String,Object>();var cohort=new LinkedHashMap<String,Object>();
        var scores=new ArrayList<List<String>>();var allGenes=new LinkedHashMap<String,Set<String>>();
        for(String age:AGES) {
            var genes=new LinkedHashSet<String>();int pairs=0,panels=0,nuclei=0;
            for(String subtype:subtypes) {
                var panel=byGroup.getOrDefault(new Group(age,subtype),List.of());var f=new LinkedHashSet<String>();var terms=new ArrayList<String>();
                for(var pair:panel) { genes.add(pair.gene());terms.add(pair.gene());f.add(markers.get(pair).values().get(3)); }
                var c=counts.get(subtype);
                String n=c==null?"":c.get(age.equals("adult")?6:7);
                if(!n.isEmpty())nuclei+=Integer.parseInt(n);
                if(!panel.isEmpty())panels++;
                if(f.size()>1)warnings.add("Multiple published F-beta values for "+age+" "+subtype+". All values are retained.");
                if(c==null)warnings.add("Missing Data 7 counts for "+subtype+".");
                pairs+=panel.size();
                scores.add(List.of(age,subtype,n,Integer.toString(panel.size()),String.join("|",f),String.join("|",terms)));
            }
            allGenes.put(age,genes);
            cohort.put(age,Map.of("minimal_marker_pairs",pairs,"distinct_genes",genes.size(),"reported_subtype_panels",panels,"data7_nuclei",nuclei));
        }
        var shared=new LinkedHashSet<>(allGenes.get("adult"));shared.retainAll(allGenes.get("pediatric"));
        int sharedPairs=0,ageFlagConflicts=0,reuseFlagConflicts=0;
        for(var entry:markers.entrySet()) {
            var pair=entry.getKey();var flags=entry.getValue().values();
            String other=pair.age().equals("adult")?"pediatric":"adult";
            boolean samePair=markers.containsKey(new Pair(other,pair.subtype(),pair.gene()));
            if(samePair && pair.age().equals("adult")) sharedPairs++;
            if(flags.get(5).equals("1")==samePair) ageFlagConflicts++;
            int repeated=geneUse.get(pair.age()).get(pair.gene());
            if(flags.get(7).equals("1")!=(repeated>1)) reuseFlagConflicts++;
        }
        summary.put("shared_subtype_gene_pairs",sharedPairs);
        summary.put("age_specific_flag_disagreements",ageFlagConflicts);
        summary.put("subtype_reuse_flag_disagreements",reuseFlagConflicts);
        if(ageFlagConflicts+reuseFlagConflicts>0) warnings.add("Published age or subtype-reuse flags disagree with the observed pairs. Source flags are retained.");
        write(stage.resolve("minimal_markers.tsv"),"age\tsheet_row\tsource_id\tsubtype\tgene\tpublished_fbeta\toverlap_reference\tage_specific\tnon_coding\tmultiple_cell_types",markerRows);
        write(stage.resolve("subtype_scores.tsv"),"age\tsubtype\tpublished_nuclei\tmarker_count\tpublished_fbeta_values\tmarker_genes",scores);
        write(stage.resolve("reference_marker_tests.tsv"),"sheet_row\tsubtype\treference_gene\tp_value\tavg_log2FC\tpct_1\tpct_2\tadjusted_p\tholm_p",tests);
        write(stage.resolve("published_counts.tsv"),"subtype\tshared\tpediatric_specific\tadult_specific\ttotal_markers\tcombined_nuclei\tadult_nuclei\tpediatric_nuclei",new ArrayList<>(counts.values()));
        summary.put("cohorts",cohort);summary.put("data7_subtypes",counts.size());summary.put("shared_distinct_genes",shared.size());summary.put("external_reference_tests",tests.size());
        return summary;
    }
    private Map<String,Object> expanded(Path file,Path stage) throws IOException {
        var all=new ArrayList<List<String>>();int[] totals=new int[3];int[] mismatches={0};
        try(var book=new DeepRipeWorkbook(file)) {
            for(String subtype:counts.keySet()) {
                int[] observed=new int[3];
                book.rows(subtype,(n,r)->{
                    if(n==1){header(r,subtype,"intersect","paediatric_specific","adult_specific");return;}
                    for(int i=0;i<3;i++) if(!at(r,i).isBlank()) {
                        all.add(List.of(subtype,CATEGORIES.get(i),Integer.toString(n),r.get(i)));observed[i]++;totals[i]++;
                    }
                });
                for(int i=0;i<3;i++) if(observed[i]!=Integer.parseInt(counts.get(subtype).get(i+1))) {
                    mismatches[0]++;warnings.add("Data 7 and Data 8 disagree for "+subtype+" "+CATEGORIES.get(i)+". Retain the source list and reported count.");
                }
            }
        }
        write(stage.resolve("binary_markers.tsv"),"subtype\tcategory\tsheet_row\tgene",all);
        return Map.of("binary_list_rows",all.size(),"shared",totals[0],"pediatric_specific",totals[1],"adult_specific",totals[2],"disagreements_with_data7",mismatches[0]);
    }
    private Map<String,Object> compare(Map<String,String> opts,Path stage) throws IOException {
        var details=new LinkedHashMap<String,Object>();var rows=new ArrayList<List<String>>();
        for(String age:AGES) {
            String key="compare-"+age;if(!opts.containsKey(key))continue;
            var supplied=DelimitedData.read(input(opts,key));int cl=supplied.column("clusterName"),gene=supplied.column("markerGene"),fb=supplied.column("score");
            Map<Pair,String> actual=new LinkedHashMap<>();Set<String> groups=new LinkedHashSet<>();
            for(String[] r:supplied.rows()) {
                var pair=new Pair(age,r[cl],r[gene]);check(!pair.subtype().isBlank() && !pair.gene().isBlank(),"Missing original cluster/marker in "+key);
                score(r[fb],key);check(actual.putIfAbsent(pair,r[fb])==null,"Duplicate original marker pair "+pair);groups.add(pair.subtype());
            }
            var union=new LinkedHashSet<Pair>();for(var p:markers.keySet())if(p.age().equals(age))union.add(p);union.addAll(actual.keySet());
            int both=0,reported=0,runs=0;
            for(Pair p:union) {
                var m=markers.get(p);String original=actual.get(p),pub=m==null?"":m.values().get(3),delta="";
                String state;
                if(m!=null && original!=null) {state="both";both++;delta=Double.toString(Double.parseDouble(original)-Double.parseDouble(pub));}
                else if(m==null){state="run_only";runs++;} else {state="published_only";reported++;}
                rows.add(List.of(age,p.subtype(),p.gene(),state,pub,original==null?"":original,delta,Boolean.toString(groups.contains(p.subtype()))));
            }
            details.put(age,Map.of("both",both,"published_only",reported,"run_only",runs,"run_subtypes",groups.size()));
        }
        if(!details.isEmpty())write(stage.resolve("comparison.tsv"),"age\tsubtype\tgene\tcategory\tpublished_fbeta\trun_fbeta\trun_minus_published\tsubtype_present_in_run",rows);
        return details;
    }
}
