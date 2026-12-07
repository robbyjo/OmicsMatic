/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.*;
import com.google.gson.Gson;

/** P104's position-ordered conversion of signed PLINK --r pairs and gene-specific Z scores. */
final class CaviarPrepareLd {
    static final String HELP="""
            caviar prepare-ld --z ID_Z --ld-pairs PLINK.ld --out NEW_DIRECTORY [--profile p104|standard]
                ID/Z data use two columns with an optional rsid z header. Provide signed PLINK --r pairs.
                Writes source-labelled.tsv, keyed-ld.tsv, locus.ld, ld-variants.tsv and locus.z.
            """;
    private CaviarPrepareLd() {}
    private record Pair(String a,String b) {
        static Pair ordered(String a,String b) {return a.compareTo(b)<0?new Pair(a,b):new Pair(b,a);}
    }

    static int run(String[] args,PrintStream out,PrintStream err) {
        try {
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),Set.of("z","ld-pairs","profile","out"));
            int[] code={0};
            FollowupSupport.transaction(opts,"caviar-prepare-ld",(dir,manifest)->{
                var warnings=new ArrayList<String>();Path work=Files.createDirectory(dir.resolve("work"));
                String profile=opts.getOrDefault("profile","p104");
                try {
                    if (!Set.of("p104","standard").contains(profile)) throw new IOException("Choose --profile p104 or standard.");
                    Path z=CaviarInputs.requireFile(opts,"z"),pairs=CaviarInputs.requireFile(opts,"ld-pairs");
                    manifest.put("input_sha256",Map.of("z",FollowupSupport.hash(z),"ld-pairs",FollowupSupport.hash(pairs)));
                    convert(z,pairs,work,profile.equals("p104"),warnings,manifest);
                    try (var paths=Files.list(work)) {for (var p:paths.toList()) Files.move(p,dir.resolve(p.getFileName()));}
                } catch (NoSuchFileException missing) {
                    code[0]=3;warnings.add("SKIP3. "+missing.getMessage()+" Restore the input or record the untested locus.");
                } catch (Exception failure) {
                    code[0]=2;warnings.add("FAIL2. "+failure.getMessage()+" Recheck the signed PLINK --r pairs, variant IDs and chromosome positions, then select a fresh output directory.");
                } finally {
                    FollowupSupport.removeTree(work);
                    if (code[0]!=0) for (String f:List.of("source-labelled.tsv","keyed-ld.tsv","locus.ld","locus.z","ld-variants.tsv")) Files.deleteIfExists(dir.resolve(f));
                }
                String status=code[0]==3?"skipped":code[0]==2?"failed":warnings.isEmpty()?"completed":"completed-with-warnings";
                manifest.put("profile",profile);manifest.put("warnings",warnings);manifest.put("analysis_status",status);
                Files.writeString(dir.resolve("analysis-status.json"),new Gson().toJson(Map.of("status",status,"exit_code",code[0]))+"\n");
                if (!warnings.isEmpty()) Files.writeString(dir.resolve("WARNINGS.md"),String.join("\n\n",warnings)+"\n");
            });
            Path dest=Path.of(opts.get("out"));if(Files.exists(dest.resolve("WARNINGS.md")))err.print(Files.readString(dest.resolve("WARNINGS.md")));
            if (code[0]==0)out.println("Wrote ordered CAVIAR locus inputs to "+dest);
            return code[0];
        } catch (Exception e){err.println("FAIL2. "+e.getMessage()+". See caviar --help.");return 2;}
    }

    static void convert(Path zfile,Path pairs,Path work,boolean p104,List<String> warnings,Map<String,Object> manifest) throws IOException {
        var scores=new LinkedHashMap<String,String>();int zeros=0,duplicates=0;
        try (var in=VisiumInputs.reader(zfile)) {
            String line=in.readLine();
            if (List.of(FinemapTables.fields(line)).equals(List.of("rsid","z"))) line=in.readLine();
            for (;line!=null;line=in.readLine()) {
                String[] r=FinemapTables.fields(line);
                if (r.length!=2 || invalid(r[0])) throw new IOException("Expected a variant ID and signed Z per row.");
                double z=FinemapTables.number(r[1],"signed Z");if (p104 && z==0){zeros++;continue;}
                if (scores.put(r[0],r[1])!=null) duplicates++;
            }
        }
        if (zeros>0) warnings.add("P104 excluded "+zeros+" exactly zero Z rows before matching the PLINK variants.");
        if (duplicates>0) warnings.add("Source last-row lookup retained the final signed score for "+duplicates+" repeated variant rows.");
        if (scores.isEmpty()) throw new NoSuchFileException("No eligible gene-specific signed scores.");
        var bp=new LinkedHashMap<String,Long>();var data=new HashMap<Pair,String>();String chromosome=null;int repeated=0;
        try (var in=VisiumInputs.reader(pairs)) {
            if (!List.of(FinemapTables.fields(in.readLine())).equals(List.of("CHR_A","BP_A","SNP_A","CHR_B","BP_B","SNP_B","R")))
                throw new IOException("Expected PLINK --r header CHR_A BP_A SNP_A CHR_B BP_B SNP_B R.");
            for (String line;(line=in.readLine())!=null;) {
                String[] r=FinemapTables.fields(line);
                if (r.length!=7) throw new IOException("Malformed PLINK signed LD pair.");
                if (!scores.containsKey(r[2]) || !scores.containsKey(r[5])) continue;
                if (!r[0].equals(r[3]) || (chromosome!=null && !chromosome.equals(r[0]))) throw new IOException("A locus must use one chromosome.");
                chromosome=r[0]; position(bp,r[2],r[1]);position(bp,r[5],r[4]);
                if (r[2].equals(r[5])) continue;
                double correlation=FinemapTables.number(r[6],"signed LD");
                if (Math.abs(correlation)>1) throw new IOException("PLINK R is outside [-1,1].");
                if (data.put(Pair.ordered(r[2],r[5]),r[6])!=null) repeated++;
            }
        }
        if (data.isEmpty() || bp.size()<2) throw new NoSuchFileException("No surviving distinct SNP pair in PLINK --r input.");
        int absent=scores.size()-bp.size();
        if (absent>0) warnings.add(absent+" requested score IDs are absent from the retained LD pairs.");
        if (repeated>0) warnings.add("The source's final entry was used for "+repeated+" repeated LD pairs.");
        var axis=new ArrayList<>(bp.keySet());axis.sort(Comparator.comparingLong(bp::get));
        if (new HashSet<>(bp.values()).size()!=bp.size()) {
            warnings.add("Two or more retained variants have the same base position. Perl hash iteration can reorder ties. The output preserves first appearance in the LD pairs within each tied position.");
        }
        long expected=(long)axis.size()*(axis.size()-1)/2;
        if (data.size()!=expected) throw new IOException("Incomplete signed matrix: expected "+expected+" distinct pairs for "+axis.size()+" variants, found "+data.size()+".");
        double maximum=0;
        for (String id:axis) maximum=Math.max(maximum,Math.abs(Double.parseDouble(scores.get(id))));
        if (p104 && maximum<2) throw new NoSuchFileException("P104 maximum absolute Z is "+maximum+" (required at least 2).");
        try(var original=Files.newBufferedWriter(work.resolve("source-labelled.tsv"));
            var keyed=Files.newBufferedWriter(work.resolve("keyed-ld.tsv"));var numeric=Files.newBufferedWriter(work.resolve("locus.ld"));
            var z=Files.newBufferedWriter(work.resolve("locus.z"));var a=Files.newBufferedWriter(work.resolve("ld-variants.tsv"))) {
            original.write("\t"+String.join("\t",axis)+"\t\n");keyed.write("rsid\t"+String.join("\t",axis)+"\n");a.write("rsid\n");
            for (int i=0;i<axis.size();i++) {
                String id=axis.get(i);z.write(id+"\t"+scores.get(id)+"\n");a.write(id+"\n");keyed.write(id);original.write(id+"\t");
                for (int j=0;j<axis.size();j++) {
                    String r=i==j?"1":data.get(Pair.ordered(id,axis.get(j)));
                    original.write(r+"\t");keyed.write("\t"+r);if (j>0) numeric.write('\t');numeric.write(r);
                }
                original.write('\n');keyed.write('\n');numeric.write('\n');
            }
        }
        manifest.put("variants",axis.size());manifest.put("signed_pairs",expected);manifest.put("max_abs_z",maximum);
        warnings.add("PLINK pair data do not carry counted-allele labels. Verify that signed R and Z use the same alleles before interpreting the fine-mapping results.");
    }
    private static boolean invalid(String s) {return s.isBlank() || s.equals(".") || s.equals("NA");}
    private static void position(Map<String,Long> bp,String id,String text) throws IOException {
        long position=Long.parseLong(text);Long previous=bp.put(id,position);
        if (invalid(id) || position<1 || previous!=null && previous!=position)
            throw new IOException("Invalid or inconsistent base position for "+id+".");
    }
}
