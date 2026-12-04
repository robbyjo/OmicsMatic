/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.FollowupSupport.*;

final class EasyQcCli {
    private EasyQcCli() {}
    private static final String HELP = """
        easyqc --profile P150|P162 --studies studies.tsv --out NEW
          [--rscript Rscript] [--r-library DIRECTORY] [--controls controls.tsv] [--timeout SECONDS]
        Study manifest: study, input, reference, build, reference_build, n (tab-separated).
        GWAS: id, chr, pos, ea, oa, beta, se, p, eaf; optional info and strand.
        Reference: chr, pos, a1, a2, af on the positive strand; af is the frequency of a1.
        P150 requires GRCh37 and filters biallelic SNPs by MAF, optional INFO and panel membership.
        P162 harmonizes variants and reports P-Z, allele-frequency, and SE-N diagnostics.
        Optional P162 positive controls: id, effect_allele, expected_sign (+ or -).
        Exit 3: Rscript or EasyQC 23.8 unavailable. Install the runtime and retry. See WARNINGS.md.
        """;
    private static final List<String> COLUMNS = List.of("study","input","reference","build","reference_build","n");
    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            var opts = options(args, Set.of("profile","studies","out","controls","rscript","r-library","timeout"));
            String profile = required(opts,"profile");
            if (!Set.of("P150","P162").contains(profile)) throw new IOException("Select --profile P150 or P162");
            if (profile.equals("P150") && opts.containsKey("controls")) throw new IOException("--controls applies to P162");
            int[] code = {0};
            externalTransaction(opts,"easyqc", (dir,manifest) -> {
                Path marker = dir.resolve("runtime-unavailable.txt");
                try {
                    Map<Path,String> hashes = new LinkedHashMap<>();
                    Path studies = Path.of(required(opts, "studies")).toRealPath();
                    hashes.put(studies, hash(studies));
                    List<String> normalized = new ArrayList<>(List.of(String.join("\t",COLUMNS)));
                    List<String> sampleNames = new ArrayList<>();
                    try (var reader = Files.newBufferedReader(studies)) {
                        if (!normalized.get(0).equals(reader.readLine())) throw new IOException("Expected study manifest header: "+normalized.get(0));
                        for (String line; (line=reader.readLine()) != null;) {
                            String[] row = line.split("\t",-1);
                            if (row.length != 6 || row[0].isBlank() || sampleNames.contains(row[0]))
                                throw new IOException("Invalid or repeated study in manifest at line "+(normalized.size()+1));
                            if (row[3].isBlank() || !row[3].equals(row[4]) || (profile.equals("P150") && !row[3].equals("GRCh37")))
                                throw new IOException("Incompatible study and reference builds for "+row[0]+". Supply matched coordinates.");
                            if (Long.parseLong(row[5]) <= 0) throw new IOException("Study sample size must be positive");
                            for (int i=1; i<=2; i++) {
                                Path input = studies.getParent().resolve(row[i]).toRealPath();
                                if (!hashes.containsKey(input)) hashes.put(input,hash(input));
                                row[i] = input.toString();
                            }
                            normalized.add(String.join("\t",row));
                            sampleNames.add(row[0]);
                        }
                    }
                    if (sampleNames.isEmpty()) throw new IOException("Study manifest is empty");
                    Files.write(dir.resolve("inputs.tsv"),normalized);
                    if (opts.containsKey("controls")) {
                        Path controls = Path.of(opts.get("controls")).toRealPath();
                        hashes.put(controls,hash(controls));
                        Files.copy(controls,dir.resolve("controls-input.tsv"));
                    }
                    try (var stream = EasyQcCli.class.getResourceAsStream("easyqc.R")) {
                        if (stream == null) throw new IOException("Packaged easyqc.R is missing");
                        Files.copy(stream,dir.resolve("easyqc.R"));
                    }
                    String rscript = executable(opts.getOrDefault("rscript","Rscript"));
                    String library = opts.getOrDefault("r-library",System.getenv("OMICS_EASYQC_R_LIB"));
                    if (library != null && !library.isBlank()) library=Path.of(library).toAbsolutePath().toString();
                    try {
                        process(List.of(rscript,"--vanilla","easyqc.R",profile,library==null?"-":library),dir,integer(opts,"timeout",3600,1,86400));
                    } catch (IOException failure) {
                        if (failure.getCause() instanceof IOException && failure.getMessage().startsWith("Cannot run program"))
                            Files.writeString(marker,"Cannot start Rscript at "+rscript);
                        throw failure;
                    }
                    EasyQcDiagnostics.write(dir,sampleNames);
                    RegenieRuntime.verify(hashes);
                    Map<String,String> provenance = new TreeMap<>();
                    hashes.forEach((path,digest) -> provenance.put(path.toString(),digest));
                    manifest.put("input_sha256",provenance);
                    manifest.put("easyqc_version","23.8");
                    boolean warned=Files.exists(dir.resolve("WARNINGS.md"));
                    if (warned) err.println(Files.readString(dir.resolve("WARNINGS.md")));
                    manifest.put("analysis_status",warned?"completed-with-warnings":"completed");
                    manifest.put("result_admitted",true);
                    out.println("EasyQC results: "+opts.get("out"));
                } catch (Exception failure) {
                    boolean skipped = Files.isRegularFile(marker);
                    String detail = skipped ? Files.readString(marker) : String.valueOf(failure.getMessage());
                    NativeToolSupport.quarantine(dir);
                    code[0] = skipped ? 3 : 2;
                    String action=skipped ? "Install EasyQC 23.8 and its R dependencies. Set --rscript and --r-library, then retry in a new directory." :
                        "Check the manifest, input columns, allele orientation and partial/external.log. Retry in a new output directory.";
                    String message = (skipped?"SKIPPED ANALYSIS. ":"EASYQC FAILED. ")+detail+"\n"+action+"\n";
                    Files.writeString(dir.resolve("WARNINGS.md"),message);
                    manifest.put("analysis_status",skipped?"skipped-dependency-unavailable":"failed");
                    manifest.put("result_admitted",false);
                    err.print(message);
                }
            });
            return code[0];
        } catch (Exception failure) { err.println("EASYQC FAILED. "+failure.getMessage()); return 2; }
    }
}
