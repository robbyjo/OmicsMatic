/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.HumanPrecursorSearch.*;

/** Enumerate compatible precursor candidates and check reported assignments without a licensed engine. */
public final class HumanPrecursorsCli {
    private HumanPrecursorsCli() {}
    private static final String HELP="""
            human-precursors (--queries TSV | --pepxml XML) --fasta FILE --out NEW [--emit-candidates]
              TSV columns: index, spectrum, charge, observed_mass (neutral Da), tab-separated.
              XML: original PXD083610 MSFragger 4.1 top-hit profile. Gzip inputs may use .gz.
              --decoys supplied|philosopher-5.1.1  Default supplied. Rebuild only from full reverse pairs.
              --mass-basis final|residues  Filter final neutral mass (default) or unmodified residue sum.
              TSV only: --ppm 20 --isotopes 0/1/2 --variable-limit 3 --clip-m true
                        --block-proline false --acetyl true --decoy-prefix rev_
              Human tryptic digest, 7-50 residues, up to two missed cuts, 500-5000 Da.
              Fixed carbamidomethyl C, variable oxidation of M and protein N-terminal acetylation.
              --emit-candidates writes one row per matched position and composition. Can be very large.
              WARNING. Licensed search skipped. Candidate masses alone cannot identify peptides or estimate FDR.
              SKIP3. Supply missing readable files or skip. FAIL2. Check input format, settings and output.
              NO_RESULT. Review summary.tsv and WARNINGS.md. See docs/literature/human-precursors.md.
            """;

    public static int run(String[] args) { return run(args,System.out,System.err); }

    public static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || args.length==1 && Set.of("-h","--help").contains(args[0])) {
            out.print(HELP);
            return 0;
        }
        List<String> warnings=new ArrayList<>();
        int[] exit={0};
        try {
            List<String> tokens=new ArrayList<>(Arrays.asList(args));
            boolean emit=tokens.remove("--emit-candidates");
            Set<String> settings=Set.of("ppm","isotopes","variable-limit","block-proline","clip-m","acetyl","decoy-prefix");
            var allowed=new HashSet<>(Set.of("fasta","queries","pepxml","out","decoys","mass-basis"));
            allowed.addAll(settings);
            var options=FollowupSupport.options(tokens.toArray(String[]::new),allowed);
            boolean xml=options.containsKey("pepxml");
            check(xml!=options.containsKey("queries"),"Choose exactly one of --queries or --pepxml");
            check(!xml || Collections.disjoint(settings,options.keySet()),"Cannot override the deposited pepXML settings");
            String mode=options.getOrDefault("decoys","supplied");
            check(Set.of("supplied","philosopher-5.1.1").contains(mode),"Invalid --decoys mode");
            boolean rebuild=!mode.equals("supplied");
            Profile profile=Profile.parse(options);
            String source=xml?"pepxml":"queries";
            Path db=Path.of(FollowupSupport.required(options,"fasta"));
            Path input=Path.of(FollowupSupport.required(options,source));
            FollowupSupport.transaction(options,"human-precursors",(root,manifest)->{
                manifest.put("source",source);
                manifest.put("decoys",mode);
                manifest.put("mass_basis",profile.residues()?"residues":"final");
                manifest.put("ppm",profile.hundredths()/100.0);
                manifest.put("isotopes",Arrays.stream(profile.isotopes()).boxed().toList());
                manifest.put("variable_limit",profile.variableLimit());
                manifest.put("decoy_prefix",profile.decoyPrefix());
                manifest.put("clip_m",profile.clip());
                manifest.put("block_proline",profile.blockProline());
                manifest.put("acetyl",profile.acetyl());
                manifest.put("emit_candidates",emit);
                warnings.add("WARNING. Licensed search skipped. These mass candidates do not establish spectrum scores, peptide identity or FDR.");
                if (xml) warnings.add("WARNING. Reported scores and masses come from the export. Compare primary and alternative assignments separately.");
                if (profile.residues()) warnings.add("WARNING. Testing a residue-sum digest limit. This is an empirical hypothesis. Compare --mass-basis final.");
                if (rebuild) warnings.add("WARNING. Explicit Philosopher 5.1.1 reconstruction. The original search database is unverified. Also compare supplied decoys.");
                Path stage=Files.createDirectory(root.resolve("run"));
                String status;
                try {
                    for (Path file:List.of(input,db))
                        if (!Files.isRegularFile(file) || !Files.isReadable(file))
                            throw new NoSuchFileException("Supply a readable file "+file);
                    String dbHash=FollowupSupport.hash(db);
                    String inputHash=FollowupSupport.hash(input);
                    manifest.put("input_sha256",Map.of(source,inputHash,"fasta",dbHash));
                    var queries=xml?HumanPepXml.read(input,manifest):table(input);
                    HumanPrecursorSearch search;
                    try (var rows=emit?Files.newBufferedWriter(stage.resolve("candidates.tsv")):null) {
                        search=new HumanPrecursorSearch(profile,queries,rows);
                        search.search(db,rebuild);
                    }
                    var metrics=search.report(stage,warnings);
                    try (var writer=Files.newBufferedWriter(stage.resolve("summary.tsv"))) {
                        writer.write("metric\tvalue\n");
                        for (var e:metrics.entrySet()) writer.write(e.getKey()+"\t"+e.getValue()+"\n");
                    }
                    check(inputHash.equals(FollowupSupport.hash(input)) && dbHash.equals(FollowupSupport.hash(db)),
                            "Input changed during analysis");
                    manifest.put("totals",metrics);
                    status=metrics.get("candidate_matches")==0?"NO_RESULT":"completed";
                    if (status.equals("NO_RESULT"))
                        warnings.add(0,"NO_RESULT. No compatible precursor. Check neutral mass units, digest rules and database.");
                } catch (IOException | IllegalArgumentException | ArithmeticException | javax.xml.stream.XMLStreamException ex) {
                    boolean skip=ex instanceof NoSuchFileException || ex instanceof AccessDeniedException;
                    exit[0]=skip?3:2;
                    status=skip?"skipped":"failed";
                    warnings.add(0,(skip?"SKIP3. Supply readable files or skip. ":"FAIL2. Check data and profile. ")+
                            message(ex)+". See human-precursors --help and retry in a fresh directory.");
                }
                if (exit[0]==0) {
                    try (var files=Files.list(stage)) {
                        for (Path p:files.toList()) Files.move(p,root.resolve(p.getFileName()));
                    }
                }
                FollowupSupport.removeTree(stage);
                manifest.put("analysis_status",status);
                Files.writeString(root.resolve("analysis-status.json"),
                        "{\"status\":\""+status+"\",\"exit_code\":"+exit[0]+"}\n");
                Files.writeString(root.resolve("WARNINGS.md"),"# human-precursors — "+status+"\n\n"+String.join("\n\n",warnings)+"\n");
            });
            warnings.forEach(err::println);
            out.println("Review WARNINGS.md and analysis-status.json in "+options.get("out"));
            return exit[0];
        } catch (Exception ex) {
            if (ex instanceof InterruptedException) Thread.currentThread().interrupt();
            err.println("FAIL2. "+message(ex)+". See human-precursors --help and choose a new output directory.");
            return 2;
        }
    }

    private static String message(Exception ex) {
        return Objects.toString(ex.getMessage(),ex.getClass().getSimpleName()).replaceAll("[\\r\\n\\t]"," ");
    }
}
