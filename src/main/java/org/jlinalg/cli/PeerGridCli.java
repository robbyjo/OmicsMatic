/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import java.util.stream.Collectors;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;
import static org.jlinalg.cli.PeerGridRules.*;

/** Select the number of PEER covariates separately for each population. */
final class PeerGridCli {
    private PeerGridCli() {}
    static final String HELP = """
            peer-tools select --profile p019|p104|p203|p212|p219|max --out NEW
              --counts TSV   group, factors, discoveries (one full curve per group)
              --tests TSV    factors, gene_id, variant_id, p (one group, complete ordered tests)
              --expression TSV --genotypes TSV --pairs TSV [--covariates TSV]
                (--factors TSV | --capture BUNDLE | --peer-matrix TSV)   native OLS scan for p212 or max
              --grid 0,5,10,...  explicit tested counts for p019, p219 and max
              max tests or scan require --alpha P --adjust none|bh --unit genes|pairs
              p104 tests require final adjusted p values, --alpha P and --unit genes|pairs
            peer-tools select --profile p183 --samples N --out NEW
              Sample-size rule only. Original PEER remains available via peer-tools --request.
            SKIP3 restore missing files. FAIL2 correct data or options and retry with NEW.
            Read WARNINGS.md and analysis-status.json. See docs/literature/peer-selection.md.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==1 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var options = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("counts","tests","samples","profile","grid","expression","genotypes","pairs",
                            "covariates","factors","capture","peer-matrix","seed","iterations","alpha","adjust","unit","out"));
            return VariantScoreAnalysis.execute("peer-tools","select",options,out,err,(dir,m,warnings) ->
                    new Job(options,dir,m,warnings).analyse());
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See peer-tools select --help.");
            return 2;
        }
    }

    record Job(Map<String,String> options, Path dir, Map<String,Object> manifest, List<String> warnings,
               List<Pin> inputs) {
        Job(Map<String,String> opts, Path dest, Map<String,Object> meta, List<String> issues) {
            this(opts,dest,meta,issues,new ArrayList<>());
        }
        Path pin(String name) throws IOException {
            var pin = input(options,name);
            inputs.add(pin);
            manifest.put(name.replace('-','_')+"_sha256",pin.sha256());
            return pin.path();
        }

        void analyse() throws Exception {
            var profile = parse(FollowupSupport.required(options,"profile"));
            var keys = options.keySet();
            var allowed = new HashSet<>(List.of("profile","out"));
            manifest.put("selection_profile",profile.name());
            if (profile == P183) {
                if (!Set.of("profile","out","samples").equals(keys)) throw new IOException("P183 needs --samples only");
                int n = integer(options.get("samples"));
                int count = sampleRule(n);
                try (var report = output(dir,"selection.tsv","samples","selected","status")) {
                    report.printRecord(n,count,count+1 >= n ? "INSUFFICIENT_SAMPLES" : "SAMPLE_BAND");
                }
                if (count+1 >= n) warnings.add("Sample-size band exceeds model capacity. Do not fit this design.");
                return;
            }
            var sources = List.of("counts","tests","expression").stream().filter(keys::contains).toList();
            if (sources.size()!=1) throw new IOException("Choose exactly one of --counts, --tests or --expression");
            String mode = sources.get(0);
            allowed.add(mode);
            allowed.add("grid");
            if (!mode.equals("counts")) {
                if (profile == MAX || profile == P104) allowed.addAll(List.of("alpha","unit"));
                if (profile == MAX) allowed.add("adjust");
            }
            if (mode.equals("expression")) {
                if (profile != P212 && profile != MAX)
                    throw new IOException("Use supplied study tests or counts for this profile. Linear scanning supports p212 or max");
                allowed.addAll(List.of("genotypes","pairs","covariates","factors","capture","peer-matrix"));
                if (keys.contains("peer-matrix")) allowed.addAll(List.of("seed","iterations"));
            }
            if (!allowed.containsAll(keys)) throw new IOException("Remove options unrelated to this input and profile");
            int[] grid = profile.grid(options.get("grid"));
            manifest.put("tested_factors",Arrays.stream(grid).boxed().toList());
            var curves = new LinkedHashMap<String,int[]>();
            PeerGridScan scan = null;
            boolean valid = true;
            if (mode.equals("counts")) {
                readCounts(grid,curves);
                warnings.add("Using supplied discovery counts. Verify common test sets, eligibility, units and correction within each group.");
            } else {
                try (var tests = new PeerGridTests(this,profile,grid)) {
                    if (mode.equals("tests")) tests.read(pin("tests"));
                    else {
                        scan = new PeerGridScan(this,grid);
                        scan.run(tests);
                    }
                    curves.put("analysis",tests.finish());
                    valid = tests.valid();
                }
            }
            report(profile,grid,curves,scan,valid);
            for (Pin input : inputs) input.check();
        }

        private void readCounts(int[] grid, Map<String,int[]> curves) throws IOException {
            try (var rows = open(pin("counts"),"group","factors","discoveries")) {
                for (var row : rows) {
                    String group = id(field(row,"group"));
                    int index = Arrays.binarySearch(grid,integer(field(row,"factors")));
                    int[] values = curves.computeIfAbsent(group,k -> {
                        int[] a = new int[grid.length];
                        Arrays.fill(a,-1);
                        return a;
                    });
                    if (index<0 || values[index]!=-1) throw new IOException("Check unexpected or duplicate count settings");
                    values[index] = integer(field(row,"discoveries"));
                }
            }
            if (curves.isEmpty() || curves.values().stream().anyMatch(a -> Arrays.stream(a).min().orElse(-1)<0))
                throw new IOException("Supply a complete discovery curve for each group");
        }

        private void report(PeerGridRules profile, int[] grid, Map<String,int[]> curves, PeerGridScan scan,
                            boolean valid) throws IOException {
            int unresolved = 0;
            if (profile == P104) warnings.add("P104 breaks maximum ties toward fewer factors as circled in Figure S23. " +
                    "The Endo series repeats 34 and lacks 38. Request the complete grid before selection.");
            if (profile == P219) warnings.add("P219 reports seven runs but Figure S4 plots 15 points. " +
                    "The authors kept 30 factors after considering overfitting. Review the curve and design manually.");
            if (profile == P212) warnings.add("P212 uses the count before the first relative gain below 1%, including declines. " +
                    "Review later rebounds. Zero baselines have undefined relative gain.");
            try (var result = output(dir,"selection.tsv","group","profile","maximum","selected","status","candidates");
                 var curve = output(dir,"curve.tsv","group","factors","discoveries","delta","relative_gain","selected")) {
                for (var entry : curves.entrySet()) {
                    int[] d = entry.getValue();
                    var choice = valid ? profile.choose(grid,d) : new Choice(null,"UNTESTABLE",List.of());
                    var chosen = choice.count();
                    result.printRecord(entry.getKey(),profile,Arrays.stream(d).max().orElseThrow(),
                            chosen==null ? "NA" : chosen,choice.reason(),choice.candidates().isEmpty() ? "NA" :
                                    choice.candidates().stream().map(String::valueOf).collect(Collectors.joining(",")));
                    for (int i = 0; i < d.length; i++) {
                        int delta = i == 0 ? 0 : d[i]-d[i-1];
                        curve.printRecord(entry.getKey(),grid[i],d[i],i==0 ? "NA" : delta,
                                i==0 || d[i-1]==0 ? "NA" : (double)delta/d[i-1],Objects.equals(chosen,grid[i]));
                    }
                    if (chosen == null) unresolved++;
                    else if (scan != null) scan.export(chosen);
                }
            }
            if (unresolved>0) warnings.add("No automatic factor count for " + unresolved +
                    " group(s). Review selection.tsv for ties, incomplete tests, insufficient signal or an unresolved plateau.");
        }
    }

    static String id(String s) throws IOException {
        if (s.isBlank() || !s.equals(s.strip()) || s.chars().anyMatch(Character::isISOControl))
            throw new IOException("Check identifiers for blank values and surrounding whitespace");
        return s;
    }
}
