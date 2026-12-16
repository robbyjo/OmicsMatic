/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

final class EmmaxOriginal {
    private EmmaxOriginal() {}

    private static final String HELP = """
            emmax kin-original --input TPED_PREFIX --method bn|ibs --executable EMMAX_KIN --runtime-version RELEASE --out DIR
            emmax assoc-original --input TPED_PREFIX --pheno FILE --kinship FILE [--covariates FILE] [--predictor-format hardcall|quantitative]
              --executable EMMAX --runtime-version RELEASE --out DIR
            Releases: beta-07Mar2010 or 2012-02-10 (official Michigan x86-64 Linux executable).
            Both accept --digits N and --timeout-seconds N. The package defaults to 10 digits for kinship and 5 for association.
            Supply recode12 PLINK .tped and .tfam files. Phenotype and covariate FID/IID pairs must follow TFAM order.
            Quantitative TPED uses one signed numeric value per sample after the four marker columns (-Z).
            Zero is observed. Use NA, N or ? for missing predictor values.
            Use NA for missing phenotypes and an explicit column of ones as the first covariate.
            Kinship output is kinship.kinf. Original association outputs are result.ps and result.reml.
            """;
    private record Release(String kinDigest, String associationDigest, String kinPrefix, int scoreColumns) {}
    private static final Map<String,Release> RELEASES = Map.of(
            "beta-07Mar2010",new Release("52b62135a0a1662fbda36d0a29bc38da4188f9a312404745260eae4f86b7b96f",
                    "6f6313f3ae2f82125fb3fa563d6e1c1947aff1413ce01dba9800292bff9ad04f","",3),
            "2012-02-10",new Release("cce230d866ab2a87da224b84d742493584d91ff65614d38fae9c99d31c6b8f9f",
                    "ae2a0ffa285b846b785efe68f0cefeb9bcd4b2a288e53e8368fd6ef01dd8a76b","a",4));

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            boolean kin = args[0].equals("kin-original");
            if (!kin && !args[0].equals("assoc-original")) throw new IllegalArgumentException("Choose kin-original or assoc-original");
            var allowed = new HashSet<>(Set.of("input","out","executable","runtime-version","digits","timeout-seconds"));
            allowed.addAll(kin ? Set.of("method") : Set.of("pheno","kinship","covariates","predictor-format"));
            Map<String,String> options = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            return VariantScoreAnalysis.execute("EMMAX",args[0],options,out,err,
                    (work,manifest,warnings) -> execute(kin,options,work,manifest,warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. "+e.getMessage()+". See emmax --help.");
            return 2;
        }
    }

    private static Path readable(Path path, String option) throws IOException {
        if (!Files.isRegularFile(path) || !Files.isReadable(path))
            throw new VariantScoreAnalysis.Unavailable("Restore the readable "+option+" file "+path);
        return path.toRealPath();
    }

    private record Sample(String family, String individual) {}

    private static List<Sample> samples(Path tfam) throws IOException {
        var ids=new ArrayList<Sample>();
        var unique=new HashSet<Sample>();
        try (var reader=Files.newBufferedReader(tfam)) {
            for (String line; (line=reader.readLine())!=null;) {
                String[] row=line.strip().split("\\s+");
                if (row.length!=6) throw new IOException("Expected six TFAM columns on row "+(ids.size()+1));
                var sample=new Sample(row[0],row[1]);
                if (!unique.add(sample)) throw new IOException("Repeated FID/IID in TFAM on row "+(ids.size()+1));
                ids.add(sample);
            }
        }
        if (ids.isEmpty()) throw new IOException("The TFAM sample list is empty");
        return ids;
    }

    private static void checkTrait(Path table,List<Sample> ids,boolean covariate) throws IOException {
        String label=covariate ? "covariates" : "pheno";
        int count=0, columns=0, measured=0;
        try (var reader=Files.newBufferedReader(table)) {
            for (String line; (line=reader.readLine())!=null;) {
                String[] row=line.strip().split("\\s+");
                if (count==0) columns=row.length;
                if (row.length!=columns || columns<3 || (!covariate && columns!=3))
                    throw new IOException("Inconsistent --"+label+" columns on row "+(count+1));
                if (count>=ids.size() || !ids.get(count).equals(new Sample(row[0],row[1])))
                    throw new IOException("Align --"+label+" FID/IID pairs to TFAM order; mismatch at row "+(count+1));
                for (int i=2;i<columns;i++) {
                    if (!covariate && row[i].equals("NA")) continue;
                    double v=Double.parseDouble(row[i]);
                    if (!Double.isFinite(v) || (covariate && i==2 && v!=1))
                        throw new IOException("Provide finite --"+label+" values, NA for missing phenotypes and a first covariate of one");
                    if (!covariate) measured++;
                }
                count++;
            }
        } catch (NumberFormatException ex) {
            throw new IOException("Invalid --"+label+" numeric value; use NA for missing phenotypes");
        }
        if (count!=ids.size()) throw new IOException("Provide one --"+label+" row for every TFAM sample");
        if (!covariate && measured<3) throw new IOException("Supply at least three finite quantitative phenotypes");
    }

    private static void checkMatrix(Path path,int size) throws IOException {
        int row=0;
        try (var reader=Files.newBufferedReader(path)) {
            for (String line; (line=reader.readLine())!=null;) {
                String[] values=line.strip().split("\\s+");
                if (++row>size || values.length!=size) throw new IOException("Expected a square kinship matrix in TFAM order");
                for (String value:values) if (!Double.isFinite(Double.parseDouble(value)))
                    throw new IOException("Kinship contains a nonfinite entry; inspect marker variation and missingness");
            }
        } catch (NumberFormatException e) {
            throw new IOException("Expected numeric kinship entries without a header");
        }
        if (row!=size) throw new IOException("Kinship matrix row count differs from TFAM");
    }

    private static final java.util.regex.Pattern DECIMAL = java.util.regex.Pattern.compile(
            "[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");

    static long checkPredictors(Path tped,int individuals,boolean quantitative) throws IOException {
        long markers=0;
        try (var reader=Files.newBufferedReader(tped)) {
            for (String line; (line=reader.readLine())!=null;) {
                int fields=0, offset=0;
                boolean firstMissing=false;
                while (offset<line.length()) {
                    while (offset<line.length() && Character.isWhitespace(line.charAt(offset))) offset++;
                    if (offset==line.length()) break;
                    int start=offset;
                    while (offset<line.length() && !Character.isWhitespace(line.charAt(offset))) offset++;
                    if (fields>=4 && quantitative) {
                        String token=line.substring(start,offset);
                        if (!token.equals("NA") && !token.equals("N") && !token.equals("?") &&
                                (!DECIMAL.matcher(token).matches() || !Double.isFinite(Double.parseDouble(token))))
                            throw new IOException("Use finite numeric predictors or NA, N, ? on quantitative TPED row "+(markers+1));
                    } else if (fields>=4) {
                        char allele=line.charAt(start);
                        if (offset!=start+1 || allele<'0' || allele>'2')
                            throw new IOException("Expected recode12 alleles 1 or 2, or a missing 0 0 pair, on TPED row "+(markers+1));
                        if ((fields&1)==0) firstMissing=allele=='0';
                        else if (firstMissing!=(allele=='0'))
                            throw new IOException("Use fully observed allele pairs or 0 0 for missing calls on TPED row "+(markers+1));
                    }
                    fields++;
                }
                if (fields!=4L+(quantitative ? 1L : 2L)*individuals) throw new IOException("TPED predictor count differs from TFAM on row "+(markers+1));
                markers++;
            }
        }
        if (markers==0) throw new IOException("Supply at least one TPED marker");
        return markers;
    }

    private static String marker(String line) throws IOException {
        int n=line.length(), i=0;
        while (i<n && Character.isWhitespace(line.charAt(i))) i++;
        while (i<n && !Character.isWhitespace(line.charAt(i))) i++;
        while (i<n && Character.isWhitespace(line.charAt(i))) i++;
        int start=i;
        while (i<n && !Character.isWhitespace(line.charAt(i))) i++;
        if (i==start) throw new IOException("Expected a marker ID in each TPED row");
        return line.substring(start,i);
    }

    private static boolean nonfinite(String scalar) {
        String text=scalar.toLowerCase(java.util.Locale.ROOT);
        return text.equals("nan") || text.equals("-nan") || text.equals("+nan") || text.equals("inf") || text.equals("-inf") || text.equals("+inf");
    }

    private static void checkScores(Path work,Path tped,Release release,Map<String,Object> manifest,List<String> warnings) throws IOException {
        Path score=work.resolve("result.ps"), reml=work.resolve("result.reml");
        if (!Files.isRegularFile(score) || !Files.isRegularFile(reml)) throw new IOException("EMMAX did not produce complete score and REML tables");
        int markers=0, undefined=0;
        try (BufferedReader scores=Files.newBufferedReader(score); BufferedReader genotypes=Files.newBufferedReader(tped)) {
            for (String genotype; (genotype=genotypes.readLine())!=null;) {
                String id=marker(genotype), line=scores.readLine();
                String[] fields=line==null ? new String[0] : line.strip().split("\\s+");
                if (fields.length!=release.scoreColumns || !fields[0].equals(id))
                    throw new IOException("Incomplete EMMAX association output or marker order mismatch at "+id);
                boolean missing=false;
                for (int i=1;i<fields.length;i++) {
                    if (nonfinite(fields[i])) missing=true;
                    else if (!Double.isFinite(Double.parseDouble(fields[i]))) throw new IOException("Unrecognized nonfinite association value");
                }
                if (missing) undefined++;
                markers++;
            }
            if (markers==0 || scores.readLine()!=null) throw new IOException("EMMAX score count differs from input markers");
        } catch (NumberFormatException ex) { throw new IOException("Unrecognized EMMAX association output"); }
        var values=Files.readAllLines(reml);
        if (values.size()!=6) throw new IOException("Expected all six original REML values");
        for (String value:values) {
            if (nonfinite(value.strip()) || !Double.isFinite(Double.parseDouble(value.strip())))
                throw new IOException("EMMAX returned an undefined REML fit; inspect the phenotype, kinship and covariate design");
        }
        manifest.put("marker_rows",markers);
        manifest.put("markers_with_nonfinite_statistics",undefined);
        if (undefined!=0) warnings.add("WARNING. "+undefined+" marker row(s) contain nonfinite original statistics. Inspect missing calls and monomorphic markers before interpreting their P values.");
    }

    private static void alias(Path source,Path target) throws IOException {
        try { Files.createSymbolicLink(target,source); }
        catch (UnsupportedOperationException | IOException ex) { Files.copy(source,target); }
    }

    private static void execute(boolean kin,Map<String,String> opts,Path work,Map<String,Object> manifest,List<String> warnings) throws Exception {
        String version=FollowupSupport.required(opts,"runtime-version");
        Release release=RELEASES.get(version);
        if (release==null) throw new IOException("Select --runtime-version beta-07Mar2010 or 2012-02-10");
        String method=opts.getOrDefault("method","bn");
        if (!Set.of("bn","ibs").contains(method)) throw new IOException("Select --method bn or ibs");
        String format=opts.getOrDefault("predictor-format","hardcall");
        if (format.equals("recode12")) format="hardcall";
        if (!Set.of("hardcall","quantitative").contains(format)) throw new IOException("Select --predictor-format hardcall or quantitative");
        boolean quantitative=format.equals("quantitative");
        int digits=FollowupSupport.integer(opts,"digits",kin?10:5,1,17);
        int timeout=FollowupSupport.integer(opts,"timeout-seconds",86400,1,Integer.MAX_VALUE);
        String exeValue=opts.get("executable");
        if (exeValue==null) throw new VariantScoreAnalysis.Unavailable("Select the matching original EMMAX binary with --executable");
        Path executable=readable(Path.of(exeValue),"--executable");
        String exeHash=FollowupSupport.hash(executable);
        if (!Files.isExecutable(executable) || !exeHash.equals(kin?release.kinDigest:release.associationDigest))
            throw new VariantScoreAnalysis.Unavailable("Supply the authenticated "+version+" "+(kin?"emmax-kin":"emmax")+" executable from the Michigan archive");
        String prefix=FollowupSupport.required(opts,"input");
        Path tfam=readable(Path.of(prefix+".tfam"),"TFAM"), tped=readable(Path.of(prefix+".tped"),"TPED");
        var hashes=new java.util.LinkedHashMap<Path,String>();
        for (Path path:List.of(executable,tped,tfam)) hashes.put(path,FollowupSupport.hash(path));
        List<Sample> ids=samples(tfam);
        manifest.put("executable_sha256",exeHash);
        manifest.put("version_from_verified_distribution",version);
        manifest.put("tfam_sha256",hashes.get(tfam));
        manifest.put("tped_sha256",hashes.get(tped));
        manifest.put("sample_count",ids.size());
        manifest.put("input_markers",checkPredictors(tped,ids.size(),quantitative));
        manifest.put("predictor_format",format);
        var cmd=new ArrayList<>(List.of(executable.toString(),"-d",Integer.toString(digits)));
        if (quantitative) cmd.add("-Z");
        if (kin) {
            if (method.equals("ibs")) cmd.add("-s");
            cmd.add("input");
            manifest.put("kinship_method",method);
        } else {
            Path phenotype=readable(Path.of(FollowupSupport.required(opts,"pheno")),"--pheno");
            Path matrix=readable(Path.of(FollowupSupport.required(opts,"kinship")),"--kinship");
            hashes.put(phenotype,FollowupSupport.hash(phenotype));
            hashes.put(matrix,FollowupSupport.hash(matrix));
            manifest.put("phenotype_sha256",hashes.get(phenotype));
            manifest.put("kinship_sha256",hashes.get(matrix));
            checkTrait(phenotype,ids,false);
            checkMatrix(matrix,ids.size());
            cmd.addAll(List.of("-t","input","-p",phenotype.toString(),"-k",matrix.toString(),"-o","result"));
            if (opts.containsKey("covariates")) {
                Path cov=readable(Path.of(opts.get("covariates")),"--covariates");
                hashes.put(cov,FollowupSupport.hash(cov));
                manifest.put("covariates_sha256",hashes.get(cov));
                checkTrait(cov,ids,true);
                cmd.addAll(List.of("-c",cov.toString()));
            }
        }
        Path inputs=work.resolve("input.tped"), samples=work.resolve("input.tfam");
        try {
            alias(tped,inputs);
            alias(tfam,samples);
            manifest.put("original_argv",cmd);
            var process=new ProcessBuilder(cmd).directory(work.toFile()).redirectErrorStream(true)
                    .redirectOutput(work.resolve("upstream.log").toFile());
            process.environment().put("LC_ALL","C");
            Process child;
            try { child=process.start(); }
            catch (IOException ex) {throw new VariantScoreAnalysis.Unavailable("Use a compatible Linux x86-64 EMMAX runtime and its required libraries");}
            try {
                if (!child.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("Original EMMAX timed out; review available resources or increase --timeout-seconds");
                if (child.exitValue()!=0) throw new IOException("Original EMMAX exited "+child.exitValue()+". Check the transposed genotype format, sample order, phenotype and model");
            } finally {
                if (child.isAlive()) {child.destroyForcibly();child.waitFor();}
            }
            if (kin) {
                String suffix=release.kinPrefix+(method.equals("ibs")?"IBS":"BN")+".kinf";
                Path result=work.resolve("input."+suffix);
                if (!Files.isRegularFile(result)) throw new IOException("The original kinship matrix was not produced; inspect the supplied markers");
                checkMatrix(result,ids.size());
                Files.move(result,work.resolve("kinship.kinf"));
            } else checkScores(work,tped,release,manifest,warnings);
            for (var item:hashes.entrySet()) if (!FollowupSupport.hash(item.getKey()).equals(item.getValue()))
                throw new IOException("An input or executable changed during the analysis; rerun with stable files");
        } finally {
            Files.deleteIfExists(inputs);
            Files.deleteIfExists(samples);
        }
    }
}
