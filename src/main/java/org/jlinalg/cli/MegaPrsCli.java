/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Single-trait candidate weights for external model selection (R037). */
final class MegaPrsCli {
    private MegaPrsCli() {}
    private static final String SHA = "c40268ad5e24d4de6ba64876e22411181f894e45637aad2f7ed89babcef7cbec";
    private static final String HELP = """
            megaprs fit --bfile PLINK_PREFIX --summary TSV[.gz] --her FRACTION --out NEW_DIR
                        --binary PATH_TO_ldak7.01.linux [--model mega|bayesr] [--window-kb 500] [--timeout 7200]
            Supply tab-separated Predictor A1 A2 n Z and ancestry-matched autosomal BED/BIM/FAM.
            --her is an independently chosen SNP heritability, 0.01 to 0.8. Outputs all candidate
            weights for separate tuning, with no individual risk estimates. See docs/megaprs.md.
            SKIP3 missing Linux x86-64 runtime or file. FAIL2 invalid data, binary or results.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            if (!args[0].equals("fit")) throw new IllegalArgumentException("Expected megaprs fit");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("out","bfile","summary","her","model","binary","window-kb","timeout"));
            return VariantScoreAnalysis.execute("megaprs","fit",opts,out,err,
                    (dir,m,w) -> fit(opts,dir,m,w));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See megaprs --help.");
            return 2;
        }
    }

    private static Pin binary(Map<String,String> opts) throws IOException {
        if (!opts.containsKey("binary") || !System.getProperty("os.name").equals("Linux")
                || !Set.of("amd64","x86_64").contains(System.getProperty("os.arch"))) {
            throw new VariantScoreAnalysis.Unavailable("Supply --binary on Linux x86-64. See docs/megaprs.md for the pinned LDAK download");
        }
        Pin exe = input(opts,"binary");
        if (!SHA.equals(exe.sha256())) throw new IOException("Unrecognized LDAK binary. Verify SHA-256 " + SHA + " per docs/megaprs.md");
        if (!Files.isExecutable(exe.path())) {
            throw new VariantScoreAnalysis.Unavailable("Grant execute permission on " + exe.path());
        }
        return exe;
    }

    private static void fit(Map<String,String> opts, Path dir, Map<String,Object> m, List<String> warnings) throws Exception {
        String model = opts.getOrDefault("model","mega");
        if (!Set.of("mega","bayesr").contains(model)) throw new IOException("Choose --model mega or bayesr");
        double her = number(FollowupSupport.required(opts,"her"),"SNP heritability");
        if (her < 0.01 || her > 0.80) throw new IOException("Supply --her between 0.01 and 0.80");
        int window = FollowupSupport.integer(opts,"window-kb",500,1,100000);
        int timeout = FollowupSupport.integer(opts,"timeout",7200,1,604800);
        String prefix = FollowupSupport.required(opts,"bfile");
        var pins = new LinkedHashMap<String,Pin>();
        var hashes = new LinkedHashMap<String,String>();
        for (String ext : List.of("bed","bim","fam")) pins.put(ext, Pin.read(Path.of(prefix+"."+ext).toAbsolutePath().normalize()));
        pins.put("summary",input(opts,"summary"));
        pins.forEach((k,p) -> hashes.put(k,p.sha256()));
        m.put("megaprs_sha256",hashes);
        Path scratch = Files.createDirectory(dir.resolve("ldak"));
        Path aligned = scratch.resolve("aligned.tsv");
        var panel = MegaPrsPanel.read(pins.get("fam").path(),pins.get("bim").path(),pins.get("bed").path(),
                pins.get("summary").path(),aligned);
        m.put("aligned_sha256",FollowupSupport.hash(aligned));
        m.put("reference_samples",panel.samples());
        m.put("predictors",panel.variants().size());
        m.put("reversed_alleles",panel.reversed());

        Pin exe = binary(opts);
        pins.put("binary",exe);
        hashes.put("binary",exe.sha256());
        for (String ext : List.of("bed","bim","fam")) {
            Files.createSymbolicLink(scratch.resolve("panel."+ext),pins.get(ext).path());
        }
        for (Pin pin : pins.values()) pin.check();
        List<String> cors = List.of(exe.path().toString(),"--calc-cors","cors","--bfile","panel",
                "--window-kb",Integer.toString(window),"--max-threads","1","--random-seed","42");
        List<String> fit = List.of(exe.path().toString(),"--mega-prs","weights","--summary","aligned.tsv",
                "--cors","cors","--model",model,"--skip-cv","YES","--max-threads","1","--random-seed","42",
                "--summary-imputation","NO","--her",Double.toString(her));
        m.put("ldak_commands",List.of(cors,fit));
        stage(cors,dir.resolve("correlations.log"),scratch,timeout,warnings);
        var root = Files.readAllLines(product(scratch,"cors.cors.root"));
        if (!root.contains("Num_Samples_Used "+panel.samples())
                || !root.contains("Num_Predictors_Used "+panel.variants().size())) {
            throw new IOException("LDAK excluded reference samples or predictors. Recheck panel QC");
        }
        exe.check();
        stage(fit,dir.resolve("fit.log"),scratch,timeout,warnings);
        for (Pin pin : pins.values()) pin.check();
        int models = model.equals("mega") ? 45 : 35;
        String grid = model.equals("mega") ? "3b1f9f872bf6067f5b66f43eebe56808c0410f38117d81ec8ef5fbf1452106ac"
                : "466c7b8161e4c578f2e49185b491445bab36447d2b22cac7824edc3397bb0ea9";
        Path params = product(scratch,"weights.parameters");
        if (!FollowupSupport.hash(params).equals(grid)) throw new IOException("Unexpected LDAK model parameters");
        Files.move(params,dir.resolve("parameters.tsv"));
        m.put("models",models);
        var arch = Files.readAllLines(product(scratch,"weights.arch"));
        if (arch.size()!=3) throw new IOException("Unexpected architecture file");
        double fitted = estimate(arch.get(0),"Heritability");
        double power = estimate(arch.get(1),"Power");
        double inflation = estimate(arch.get(2),"Inflation");
        if (Math.abs(fitted-her)>0.00005001 || !Set.of(-1.0,-0.75,-0.5,-0.25,0.0).contains(power) || inflation<=0) {
            throw new IOException("Unexpected LDAK heritability, power or inflation estimate");
        }
        m.put("power",power);
        m.put("inflation",inflation);
        writeResults(panel,models,scratch,dir);
        Files.move(scratch.resolve("weights.arch"),dir.resolve("architecture.txt"));
        Files.move(scratch.resolve("cors.cors.root"),dir.resolve("correlations.txt"));
        FollowupSupport.removeTree(scratch);
        warnings.add("WARNING. LDAK estimated inflation " + inflation + " and power " + power
                + ". Review these estimates and ancestry/build compatibility. Select among " + models
                + " candidate models in independent tuning data, then evaluate on held-out data.");
    }

    private static double estimate(String line, String key) throws IOException {
        if (!line.startsWith(key+" ")) throw new IOException("Missing architecture estimate " + key);
        return number(line.substring(key.length()+1),key);
    }

    private static Path product(Path scratch,String name) throws IOException {
        Path p = scratch.resolve(name);
        if (!Files.isRegularFile(p) || Files.size(p)==0) throw new IOException("Missing or empty LDAK output " + name);
        return p;
    }

    private static void stage(List<String> cmd, Path log, Path scratch, int timeout, List<String> warnings) throws Exception {
        int code = process(cmd,log,scratch,timeout);
        if (code!=0) throw new IOException("LDAK " + cmd.get(1) + " exited " + code + ". " + diagnostic(log));
        boolean done = false;
        try (var in = Files.newBufferedReader(log)) {
            for (String line; (line=in.readLine())!=null;) {
                String lower = line.toLowerCase(Locale.ROOT);
                if (lower.startsWith("error") || lower.contains("failed to converge") || lower.contains("did not converge")) {
                    throw new IOException("LDAK " + cmd.get(1) + ". " + line);
                }
                if (lower.startsWith("warning")) warnings.add("WARNING. LDAK " + cmd.get(1) + ". " + line);
                if (line.startsWith("Mission completed.")) done = true;
            }
        }
        if (!done) throw new IOException("Incomplete LDAK " + cmd.get(1) + " run");
    }

    static void writeResults(MegaPrsPanel panel,int models,Path scratch,Path dir) throws IOException {
        String[] header = new String[models+4], probs = new String[models+1];
        header[0]=probs[0]="Predictor";
        header[1]="A1";
        header[2]="A2";
        header[3]="Centre";
        for (int i=1;i<=models;i++) header[i+3]=probs[i]="Model"+i;
        try (var effects=Files.newBufferedReader(product(scratch,"weights.full.effects"));
             var posterior=Files.newBufferedReader(product(scratch,"weights.full.probs"));
             var weights=Files.newBufferedWriter(dir.resolve("results.tsv"));
             var probabilities=Files.newBufferedWriter(dir.resolve("probabilities.tsv"))) {
            if (!String.join(" ",header).equals(effects.readLine()) || !String.join(" ",probs).equals(posterior.readLine())) {
                throw new IOException("Unexpected MegaPRS effect or probability header");
            }
            weights.write(String.join("\t",header)+"\n");
            probabilities.write(String.join("\t",probs)+"\n");
            for (var snp:panel.variants()) {
                String line = effects.readLine(), pLine = posterior.readLine();
                if (line==null || pLine==null) throw new IOException("Truncated MegaPRS results at " + snp.id());
                String[] w=line.split(" "), p=pLine.split(" ");
                if (w.length!=header.length || p.length!=probs.length || !w[0].equals(snp.id()) || !p[0].equals(snp.id())
                        || !w[1].equals(snp.a1()) || !w[2].equals(snp.a2()) || Math.abs(number(w[3],"Centre")-snp.centre())>5.01e-7) {
                    throw new IOException("MegaPRS row disagrees with reference at " + snp.id());
                }
                for (int i=1;i<=models;i++) {
                    number(w[i+3],"effect");
                    double prob = number(p[i],"probability");
                    if (prob<0 || prob>1) throw new IOException("Invalid model probability at " + snp.id());
                }
                weights.write(String.join("\t",w)+"\n");
                probabilities.write(String.join("\t",p)+"\n");
            }
            if (effects.readLine()!=null || posterior.readLine()!=null) throw new IOException("Extra MegaPRS results");
        }
    }
}
