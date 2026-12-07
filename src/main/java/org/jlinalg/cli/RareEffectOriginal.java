/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;

/** Executes the exact original programs archived with RareEffect P141. */
final class RareEffectOriginal {
    private RareEffectOriginal() {}
    static final String HELP = """
            rareeffect original --bfile PREFIX --groups FILE --gene NAME --chrom CHR
                --null-model SAIGE_STEP1.rda --trait quantitative|binary --out NEW
                [--mac-threshold 10 --collapse-lof false --collapse-mis false --collapse-syn false --adaptive-ridge false]
            rareeffect original-score --bfile PREFIX --groups FILE --gene NAME --effects FILE
                --out NEW [--exclude-variants FILE]
            Runtime options: --runtime-dir DIR --rscript FILE --r-library DIR --script FILE --source FILE
                --timeout-seconds N. The fitting release is SAIGE v1.5.2, Zenodo 20933696.
            """;
    private static final String CORE="514cdb25b55dcc55657cbe057800d49050f7136be2603a8bc8c94392722d4326";
    private static final String FIT="a4d95db9609fc8d9c0737dcd75af5c316feade7355d673486b46d13d1eff8681";
    private static final String SCORE="479c00b4fe266d4e72e3e2f7cb83f2fd8fd7e8529448530f3fc4189eee93525b";
    private static final String EFFECT="gene\tCHR\tPOS\tMarkerID\tAllele1\tAllele2\tannotation\tis_UR\tAC_Allele2\tAF_Allele2\tBETA\tSE";
    private static final String H2="gene\tCHR\tgroup\th2\th2_signed\ttau_adj\tn_variants";
    private static final String PRS="IID\tPRS_lof\tPRS_mis\tPRS_syn\tPRS";

    static int run(String op,String[] args,PrintStream out,PrintStream err) {
        boolean score=op.equals("original-score");
        try {
            if (!score && !op.equals("original")) throw new IllegalArgumentException("Unrecognized original RareEffect operation "+op);
            var allowed=new HashSet<>(Set.of("out","bfile","groups","gene","runtime-dir","rscript","r-library","script","source","timeout-seconds"));
            allowed.addAll(score?Set.of("effects","exclude-variants"):Set.of("null-model","trait","chrom","mac-threshold","collapse-lof","collapse-mis","collapse-syn","adaptive-ridge"));
            var opts=FollowupSupport.options(args,allowed);
            int[] code={0};
            FollowupSupport.externalTransaction(opts,"rareeffect-"+op,(dir,manifest)->{
                Path raw=Files.createDirectory(dir.resolve("original"));
                var warnings=new ArrayList<String>();
                try {
                    execute(score,opts,raw,manifest,warnings);
                } catch (NoSuchFileException e) {
                    code[0]=3;warnings.add("SKIP3. "+e.getMessage()+" Restore the named inputs or matching SAIGE v1.5.2 installation and rerun in a fresh directory.");
                } catch (Exception e) {
                    if (e instanceof InterruptedException) Thread.currentThread().interrupt();
                    code[0]=2;warnings.add("FAIL2. "+e.getMessage()+" Inspect diagnostics/external.log or diagnostics/preflight.log, check the gene, inputs and numerical fit, then rerun in a fresh directory.");
                }
                if (code[0]!=0) Files.move(raw,dir.resolve("diagnostics"));
                String status=code[0]==3?"skipped":code[0]==2?"failed":warnings.isEmpty()?"completed":"completed-with-warnings";
                manifest.put("analysis_status",status);manifest.put("warnings",warnings);
                Files.writeString(dir.resolve("analysis-status.json"),new Gson().toJson(Map.of("status",status,"exit_code",code[0]))+"\n");
                if (!warnings.isEmpty()) Files.writeString(dir.resolve("WARNINGS.md"),String.join("\n\n",warnings)+"\n");
            });
            Path dest=Path.of(opts.get("out"));if (Files.exists(dest.resolve("WARNINGS.md"))) err.print(Files.readString(dest.resolve("WARNINGS.md")));
            if(code[0]==0) out.println("Wrote original RareEffect analysis to "+dest);
            return code[0];
        } catch (Exception e) {err.println("FAIL2. "+e.getMessage()+". See rareeffect --help.");return 2;}
    }

    private static void execute(boolean score,Map<String,String> o,Path raw,Map<String,Object> manifest,List<String> warnings) throws Exception {
        String gene=FollowupSupport.required(o,"gene");
        if (!gene.matches("[^\\s/\\\\:\\p{Cntrl}]+") || gene.equals(".") || gene.equals(".."))
            throw new IllegalArgumentException("--gene must be a single group-file identifier without path separators.");
        Path root=Path.of(o.getOrDefault("runtime-dir",System.getenv().getOrDefault("RAREEFFECT_HOME",Path.of(System.getProperty("user.home"),".local","opt","omicsmatic","rareeffect","1.5.2").toString()))).toAbsolutePath();
        String r=FollowupSupport.executable(o.getOrDefault("rscript",Files.isExecutable(root.resolve("bin/Rscript"))?root.resolve("bin/Rscript").toString():"Rscript"));
        Path script=requiredFile(o.getOrDefault("script",root.resolve("extdata/"+(score?"calculate_RareEffect_PRS.R":"run_RareEffect.R")).toString()));
        Path core=script.getParent().resolve("../R/RareEffect.R").normalize();
        if (!Files.isRegularFile(core)) core=root.resolve("source/R/RareEffect.R");
        core=requiredFile(o.getOrDefault("source",core.toString()));
        if (!FollowupSupport.hash(script).equals(score?SCORE:FIT) || !FollowupSupport.hash(core).equals(CORE))
            throw new NoSuchFileException("The supplied RareEffect sources differ from the study archive. Restore Zenodo 20933696, tagged v1.5.2.");
        manifest.put("source_commit","365deeff9149fc2b5a66da8fa3799637bcb30af3");manifest.put("core_sha256",CORE);manifest.put("script_sha256",score?SCORE:FIT);
        String library=o.getOrDefault("r-library",Files.isDirectory(root.resolve("Rlib"))?root.resolve("Rlib").toString():"");
        if (!library.isBlank() && !Files.isDirectory(Path.of(library))) throw new NoSuchFileException("No R package library at "+library);
        int timeout=FollowupSupport.integer(o,"timeout-seconds",86400,1,Integer.MAX_VALUE);
        String prefix=FollowupSupport.required(o,"bfile");
        var inputs=new LinkedHashMap<String,Path>();
        for (String k:List.of("bed","bim","fam")) inputs.put(k,requiredFile(prefix+"."+k));
        inputs.put("groups",requiredFile(FollowupSupport.required(o,"groups")));
        inputs.put(score?"effects":"null-model",requiredFile(FollowupSupport.required(o,score?"effects":"null-model")));
        if (o.containsKey("exclude-variants")) inputs.put("exclude-variants",requiredFile(o.get("exclude-variants")));
        var signatures=new LinkedHashMap<String,String>();for (var e:inputs.entrySet()) signatures.put(e.getKey(),FollowupSupport.hash(e.getValue()));
        manifest.put("input_sha256",signatures);
        String trait=score?"score":FollowupSupport.required(o,"trait");
        if (!score && !Set.of("binary","quantitative").contains(trait)) throw new IllegalArgumentException("--trait must be quantitative or binary.");
        String chrom=score?"":FollowupSupport.required(o,"chrom");
        Path probe=raw.resolve("preflight.R");
        try (InputStream in=RareEffectOriginal.class.getResourceAsStream("/org/jlinalg/cli/rareeffect-preflight.R")) {
            if (in==null) throw new IOException("The RareEffect preflight resource is missing from this JAR.");
            Files.copy(in,probe);
        }
        try {
            process(List.of(r,"--vanilla",probe.toString(),core.toString(),trait,inputs.get("fam").toString(),
                    inputs.get("bim").toString(),inputs.get("groups").toString(),gene,inputs.get(score?"effects":"null-model").toString(),chrom),
                    raw,"preflight.log",library,timeout,warnings);
        } finally {Files.deleteIfExists(probe);}
        var cmd=new ArrayList<>(List.of(r,"--vanilla",script.toString()));
        for (String k:List.of("bed","bim","fam")) option(cmd,k+"File",inputs.get(k));
        option(cmd,"groupFile",inputs.get("groups"));option(cmd,"geneName",gene);option(cmd,"outputPrefix",raw.resolve("result"));
        if (score) {
            option(cmd,"effectFile",inputs.get("effects"));
            if (inputs.containsKey("exclude-variants")) option(cmd,"commonVariantsToExclude",inputs.get("exclude-variants"));
        } else {
            option(cmd,"rdaFile",inputs.get("null-model"));option(cmd,"chrom",chrom);option(cmd,"traitType",trait);
            option(cmd,"macThreshold",FollowupSupport.integer(o,"mac-threshold",10,0,Integer.MAX_VALUE));
            option(cmd,"collapseLoF",bool(o,"collapse-lof"));option(cmd,"collapsemis",bool(o,"collapse-mis"));
            option(cmd,"collapsesyn",bool(o,"collapse-syn"));option(cmd,"apply_AR",bool(o,"adaptive-ridge"));
        }
        manifest.put("command",cmd);process(cmd,raw,"external.log",library,timeout,warnings);
        if (score) manifest.put("scored_samples",validateScores(raw.resolve("result_"+gene+"_score.txt"),inputs.get("fam")));
        else manifest.put("effect_rows",validateFit(raw,gene,chrom,warnings));
    }

    private static void process(List<String> cmd,Path dir,String log,String library,int timeout,List<String> warnings) throws Exception {
        Path dest=dir.resolve(log);ProcessBuilder b=new ProcessBuilder(cmd).directory(dir.toFile()).redirectErrorStream(true).redirectOutput(dest.toFile());
        if (!library.isBlank()) {
            String other=b.environment().getOrDefault("R_LIBS_USER","");
            b.environment().put("R_LIBS_USER",Path.of(library).toAbsolutePath()+(other.isBlank()?"":File.pathSeparator+other));
        }
        Process p;
        try {p=b.start();} catch(IOException e) {throw new NoSuchFileException("Cannot launch Rscript. Set --rscript or install the named interpreter.");}
        try {if(!p.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("RareEffect timed out after "+timeout+" seconds.");}
        finally {if (p.isAlive()){OwnedProcesses.descendants(p).forEach(ProcessHandle::destroyForcibly);p.destroyForcibly();}}
        String error="",skip="";boolean warned=false;
        try(var rd=Files.newBufferedReader(dest)){
            for(String line;(line=rd.readLine())!=null;){
                if(line.startsWith("SKIP3.")) skip=line.substring(6).trim();
                if(line.startsWith("Error") || line.startsWith("FAIL2."))error=line.trim();
                if(line.startsWith("WARNING."))warnings.add(line);
                if(line.startsWith("Warning message") || line.startsWith("Warning:"))warned=true;
            }
        }
        if(p.exitValue()!=0){
            if(!skip.isEmpty())throw new NoSuchFileException(skip);
            throw new IOException("Original R execution exited "+p.exitValue()+". "+error);
        }
        if(warned) warnings.add("Original R reported warnings. Review original/"+log+" for affected estimates.");
    }

    static int validateFit(Path raw,String gene,String chrom,List<String> warnings) throws IOException {
        var counts=new LinkedHashMap<String,Integer>();var ids=new HashSet<String>();int uncertain=0;
        Path effects=raw.resolve("result_effect.txt");
        try(var in=Files.newBufferedReader(effects);var out=Files.newBufferedWriter(raw.resolve("prediction-error-variance.tsv"))){
            header(in,EFFECT);out.write("MarkerID\tPEV_from_reported_SE\n");
            for(String line;(line=in.readLine())!=null;){
                var x=fields(line,12);
                if(!x[0].equals(gene)||!x[1].equals(chrom)||x[3].isBlank()||!ids.add(x[3])||!Set.of("lof","missense","synonymous").contains(x[6]))
                    throw new IOException("Invalid original effect identifiers in "+effects.getFileName());
                counts.merge(x[6],1,Integer::sum);double beta=number(x[10]),se=number(x[11]);
                if(Double.isNaN(beta)||Double.isNaN(se))uncertain++;
                if(se<0 || (Double.isFinite(se) && !Double.isFinite(se*se)))throw new IOException("Invalid original standard error for "+x[3]);
                out.write(x[3]+"\t"+(Double.isNaN(se)?"NA":Double.toString(se*se))+"\n");
            }
        }
        if(ids.isEmpty())throw new IOException("Original RareEffect produced no variant effects.");
        var groups=new HashSet<String>();
        try(var in=Files.newBufferedReader(raw.resolve("result_h2.txt"))){
            header(in,H2);
            for(String line;(line=in.readLine())!=null;){
                var x=fields(line,7);String group=x[2];
                if(!gene.equals(x[0])||!chrom.equals(x[1])||!groups.add(group)||!Set.of("lof","missense","synonymous","all").contains(group))
                    throw new IOException("Unexpected original heritability group "+group);
                if(Integer.parseInt(x[6])!=(group.equals("all")?ids.size():counts.getOrDefault(group,0)))throw new IOException("Effect and heritability variant counts differ for "+group);
                if(Double.isNaN(number(x[3]))||Double.isNaN(number(x[4])))uncertain++;
                number(x[5]);
            }
        }
        if(groups.size()!=4)throw new IOException("Original heritability table is incomplete.");
        if(uncertain>0) warnings.add(uncertain+" original effect or heritability rows contain missing estimates. Inspect original/result_effect.txt and original/result_h2.txt before using affected rows.");
        return ids.size();
    }
    static int validateScores(Path source,Path fam) throws IOException {
        var ids=new HashSet<String>();try(var in=Files.newBufferedReader(fam)){
            for(String line;(line=in.readLine())!=null;){String[] x=line.trim().split("\\s+");if(x.length!=6 || !ids.add(x[1]))throw new IOException("Expected six FAM columns and unique IIDs.");}
        }
        int n=0;
        try(var in=Files.newBufferedReader(source)){header(in,PRS);for(String line;(line=in.readLine())!=null;){
            String[] x=fields(line,5);if(!ids.remove(x[0]))throw new IOException("Unexpected or duplicate score IID.");
            double sum=0,scale=1;
            for(int j=1;j<=3;j++){double v=number(x[j]);sum+=v;scale+=Math.abs(v);}
            double total=number(x[4]);
            if(!Double.isFinite(sum)||!Double.isFinite(total)||Math.abs(sum-total)>1e-12*scale)throw new IOException("Missing or inconsistent original score components for "+x[0]);
            n++;
        }}
        if(n==0||!ids.isEmpty())throw new IOException("The original score file omits FAM samples.");return n;
    }
    private static double number(String v) throws IOException {
        if(v.equals("NA")||v.equals("NaN"))return Double.NaN;
        double x=Double.parseDouble(v);if(!Double.isFinite(x))throw new IOException("Nonfinite original output "+v);return x;
    }
    private static void header(BufferedReader in,String expected) throws IOException {if(!expected.equals(in.readLine()))throw new IOException("Unexpected original output header; expected "+expected);}
    private static String[] fields(String line,int width) throws IOException {String[] x=line.split("\t",-1);if(x.length!=width)throw new IOException("Incorrect original result width");return x;}
    private static Path requiredFile(String s) throws IOException {Path p=Path.of(s).toAbsolutePath().normalize();if(!Files.isRegularFile(p))throw new NoSuchFileException("Missing file "+p);return p;}
    private static String bool(Map<String,String> o,String key){return FollowupSupport.bool(o,key,false)?"TRUE":"FALSE";}
    private static void option(List<String> cmd,String key,Object value){cmd.add("--"+key+"="+value);}
}
