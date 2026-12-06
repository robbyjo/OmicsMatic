/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

final class MapsCli {
    private MapsCli() {}

    static final String HELP = """
        maps prepare | prepare-original --dataset ID --bin-size BP --autosomes N --peaks BED --features TSV
            --long-dir DIR --short-dir DIR [--sex-chroms none|X|Y|XY --range BP] --out NEW
        maps fit-call-original --reg-dir DIR --dataset REGRESSION_SET --bin-size BP --autosomes N
            [--sex-chroms none|X|Y|XY --model pospoisson|negbinom --filter FILE] --out NEW
        maps call-peaks --fits MANIFEST --bin-size BP --out NEW
        maps format-peaks | format-peaks-original --peaks FILE --bin-size BP --out NEW
        Preprocessing accepts per-chromosome FEATHER long and short reads, 1-D anchors and six-column bias features.
        Use the full regression set name (for example sample.10k) for fitting.
        The manifest has tab-separated chromosome, set (AND or XOR), and path columns; see fits.tsv from fitting.
        Upstream preparation takes --python FILE or MAPS_PYTHON. R operations take --rscript FILE or MAPS_RSCRIPT.
        Use --timeout-seconds N on original modes. Omit --model when using the original caller's optional filter.
        """;

    private static Set<String> options(String op) {
        var keys=new HashSet<String>(Set.of("bin-size","out"));
        switch (op) {
            case "prepare", "prepare-original" -> keys.addAll(Set.of("dataset","autosomes","sex-chroms","range","peaks","features","long-dir","short-dir"));
            case "fit-call-original" -> keys.addAll(Set.of("reg-dir","dataset","autosomes","sex-chroms","model","filter"));
            case "call-peaks" -> keys.add("fits");
            case "format-peaks", "format-peaks-original" -> keys.add("peaks");
            default -> throw new IllegalArgumentException("Unknown MAPS operation "+op);
        }
        if (op.endsWith("-original")) {
            keys.add(op.equals("prepare-original")?"python":"rscript");
            keys.add("timeout-seconds");
        }
        return keys;
    }

    private static void removeWork(Path root) throws IOException {
        try (var entries=Files.walk(root)) {
            for (Path p:entries.sorted(Comparator.reverseOrder()).toList()) Files.delete(p);
        }
    }

    static int run(String[] args, PrintStream stdout, PrintStream stderr) {
        if (args.length==0 || (args.length==1 && Set.of("help","--help","-h").contains(args[0]))) {
            stdout.print(HELP); return 0;
        }
        try {
            String op=args[0];
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),options(op));
            var code=new int[]{0};
            FollowupSupport.externalTransaction(opts,"maps-"+op,(stage,info)->{
                Path work=Files.createDirectory(stage.resolve("work"));
                Path products=Files.createDirectory(stage.resolve("products"));
                List<String> notes=new ArrayList<>();
                List<Path> moved=new ArrayList<>();
                try {
                    MapsInputs.positive(opts,"bin-size");
                    var inputs=MapsInputs.hashes(op,opts);
                    info.put("scientific_input_sha256",inputs);
                    Map<String,Object> result=switch(op) {
                        case "prepare" -> MapsPrepare.write(MapsInputs.preparation(opts),products);
                        case "call-peaks" -> MapsPeaks.write(opts,products);
                        case "format-peaks" -> MapsPeaks.format(opts,products);
                        default -> MapsOriginal.run(op,opts,stage,work,products,info);
                    };
                    info.put("analysis",result);
                    if (result.get("warnings") instanceof List<?> warnings)
                        for (Object warning:warnings) notes.add(warning.toString());
                    if (!inputs.equals(MapsInputs.hashes(op,opts))) throw new IOException("A scientific input changed during analysis.");
                    try (var paths=Files.list(products)) {
                        for (Path p:paths.toList()) {
                            Path target=stage.resolve(p.getFileName());
                            Files.move(p,target); moved.add(target);
                        }
                    }
                } catch (MapsOriginal.Missing | NoSuchFileException missing) {
                    code[0]=3; notes.add("SKIP3. "+missing.getMessage()+". Supply the missing file or install the listed runtime, then retry in a new output directory.");
                } catch (Exception failure) {
                    code[0]=2; notes.add("FAIL2. "+failure.getMessage()+". Inspect the input schema, requested chromosomes and upstream logs. Retry in a new output directory.");
                } finally {
                    if (code[0]!=0) for (Path p:moved) Files.deleteIfExists(p);
                    removeWork(products); removeWork(work);
                }
                String status=switch (code[0]) { case 2 -> "failed"; case 3 -> "skipped";
                    default -> notes.isEmpty()?"completed":"completed-with-warnings"; };
                info.put("analysis_status",status);
                Files.writeString(stage.resolve("analysis-status.json"),
                        "{\"status\":\""+status+"\",\"exit_code\":"+code[0]+"}\n");
                if (!notes.isEmpty()) Files.writeString(stage.resolve("WARNINGS.md"),"# MAPS "+status+"\n\n"+String.join("\n\n",notes)+"\n");
            });
            Path warning=MapsInputs.path(opts,"out").resolve("WARNINGS.md");
            if (Files.exists(warning)) stderr.print(Files.readString(warning));
            if (code[0]==0) stdout.println("Wrote MAPS results to "+opts.get("out"));
            return code[0];
        } catch (Exception failure) {
            stderr.println("FAIL2. "+failure.getMessage()+". Use maps --help and a fresh output directory.");
            return 2;
        }
    }
}
