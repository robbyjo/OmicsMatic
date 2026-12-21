/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.FollowupSupport.required;

/** Multi-trait weighting, log extraction and original LDSC orchestration for R048. */
final class SmtCli {
    private SmtCli() {}

    private static final String HELP = """
            smtpred ldsc --files A.txt,B.txt --ldsc-dir DIR --python PATH --snplist FILE
              --ref-ld-chr PREFIX --w-ld-chr PREFIX [--timeout SECONDS] --out NEW
            smtpred extract --logs A.log,B.log (--files A.txt,B.txt | --n 20000,30000) --out NEW
              Both accept --n CSV, --all-n true or --simulation-rg R (two traits, missing pair only).
            smtpred scores --files A.profile,B.profile --params DIR --out NEW
            smtpred betas --files A.txt,B.txt --params DIR --out NEW
            smtpred weights --traits A,B --params DIR --out NEW
              Replace --params DIR with --h2 CSV --n CSV --rg CSV (upper triangle by row).
              Weighting options: --mode ols|blup [--meff COUNT] [--all-traits true|false].
              Trait names default to basenames without the last extension. Override with --traits CSV.
              Default target is the first trait. Read WARNINGS.md before using any estimates.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || args[0].equals("help") || Arrays.asList(args).contains("--help")
                || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            String op=args[0];
            var keys=new HashSet<>(Set.of("traits","out","n"));
            switch (op) {
                case "ldsc","extract" -> {
                    keys.addAll(Set.of("files","all-n","simulation-rg"));
                    if (op.equals("ldsc"))
                        keys.addAll(Set.of("ldsc-dir","python","snplist","ref-ld-chr","w-ld-chr","timeout"));
                    else keys.add("logs");
                }
                case "scores","betas","weights" -> {
                    keys.addAll(Set.of("params","h2","rg","mode","meff","all-traits"));
                    if (!op.equals("weights")) keys.add("files");
                }
                default -> throw new IllegalArgumentException("Unknown smtpred operation "+op);
            }
            var o=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),keys);
            return VariantScoreAnalysis.execute("smtpred",op,o,out,err,(dir,m,w)-> {
                boolean logs=op.equals("extract");
                var files=op.equals("weights")?List.<Path>of():paths(o,logs?"logs":"files");
                List<String> names=o.containsKey("traits")?List.of(o.get("traits").split(",",-1))
                        :files.stream().map(SmtCli::stem).toList();
                if (names.size()<2 || (!files.isEmpty() && files.size()!=names.size())
                        || new HashSet<>(names).size()!=names.size())
                    throw new IOException("Supply at least two distinct traits in input file order with --traits A,B");
                for (String name:names)
                    if (!name.matches("[A-Za-z0-9_][A-Za-z0-9_-]*"))
                        throw new IOException("Use letters, digits, underscores or internal hyphens for --traits, found "+name);
                m.put("traits",names);
                var pins=new ArrayList<Pin>();
                for (Path file:files) pins.add(Pin.read(file));
                m.put(logs?"log_sha256":"file_sha256",pins.stream().map(Pin::sha256).toList());
                if (logs || op.equals("ldsc")) SmtLdsc.run(logs,files,names,o,dir,m,w);
                else SmtFit.run(op,files,names,o,dir,m,w);
                for (Pin pin:pins) pin.check();
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". See smtpred --help.");
            return 2;
        }
    }

    static List<Path> paths(Map<String,String> opts,String key) throws IOException {
        var result=new ArrayList<Path>();
        for (String name:required(opts,key).split(",",-1)) {
            if (name.isBlank()) throw new IOException("Empty filename in --"+key);
            result.add(Path.of(name).toAbsolutePath().normalize());
        }
        if (new HashSet<>(result).size()!=result.size()) throw new IOException("Duplicate file in --"+key);
        return result;
    }

    static String stem(Path file) {
        String s=file.getFileName().toString();
        int i=s.lastIndexOf('.');
        return i<0?s:s.substring(0,i);
    }

    static double[] vector(Map<String,String> o,String key,int count) throws IOException {
        String[] a=required(o,key).split(",",-1);
        if (a.length!=count) throw new IOException("Expected "+count+" comma-separated values for --"+key);
        double[] v=new double[count];
        for (int i=0;i<count;i++) v[i]=number(a[i],key);
        return v;
    }
}
