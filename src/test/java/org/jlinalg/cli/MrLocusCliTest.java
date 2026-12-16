/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class MrLocusCliTest {
    @TempDir Path tmp;
    private static final String HEADER = "variant\tchr\tbp\tmaf\tp_exposure\teffect_exposure\tother_exposure\t"
            + "beta_exposure\tse_exposure\teffect_outcome\tother_outcome\tbeta_outcome\tse_outcome\n";
    private static final String A = "a\t2\t100000\t.15\t1e-10\tA\tG\t-.2\t.02\tA\tG\t.3\t.01\n";
    private static final String B = "b\t2\t500001\t.2\t2e-10\tT\tG\t.1\t.01\tG\tT\t.4\t.03\n";
    private static final String C = "c\t2\t300001\t.12\t1e-11\tC\tA\t-.1\t.01\tA\tC\t.6\t.02\n";
    private static final String INPUT = HEADER + A + B + C;
    private static final String LD = "variant\tb\tc\ta\na\t0\t-.1\t1\nc\t.099\t1\t-.1\nb\t1\t.099\t0\n";

    private Path run(String input, String ld, boolean fit, int code, String diagnostic) throws Exception {
        Path dir = Files.createTempDirectory(tmp,"case"), out = dir.resolve("out");
        var args = new ArrayList<>(List.of("--input",Files.writeString(dir.resolve("input"),input).toString(),
                "--ld",Files.writeString(dir.resolve("ld"),ld).toString(),"--chr","2",
                "--start","300000","--end","300001","--out",out.toString()));
        if (fit) args.addAll(List.of("--rscript",dir.resolve("missing").toString()));
        else args.addAll(List.of("--mode","prune"));
        var buffer = new ByteArrayOutputStream();
        try (PrintStream log = new PrintStream(buffer)) {
            assertEquals(code, MrLocusCli.run(args.toArray(String[]::new),log,log),buffer::toString);
        }
        assertFalse(Files.exists(out.resolve("results.tsv")));
        assertFalse(Files.exists(out.resolve("work")));
        if (code != 0) {
            String warning = Files.readString(out.resolve("WARNINGS.md"));
            assertTrue(warning.contains(code == 3 ? "SKIP3" : "FAIL2"),warning);
            assertTrue(warning.contains(diagnostic),warning);
            assertTrue(buffer.toString().contains(diagnostic));
            assertFalse(Files.exists(out.resolve("instruments.tsv")));
        }
        return out;
    }

    @Test void greedySelectionUsesLabelsAndStrictThresholds() throws Exception {
        String excluded = A.replace("a\t","d\t").replace("100000","99999")
                + A.replace("a\t","e\t").replace("100000","100001").replace(".15",".01")
                + A.replace("a\t","f\t").replace("100000","100002").replace("1e-10","5e-8");
        Path out = run(INPUT+excluded,LD,false,0,"");
        String selection = Files.readString(out.resolve("selection.tsv"));
        assertTrue(selection.contains("a\tld\tc\tfalse\ttrue"));
        assertTrue(selection.contains("d\toutside_cis"));
        assertTrue(selection.contains("e\tmaf"));
        assertTrue(selection.contains("f\texposure_p"));
        var rows = Files.readAllLines(out.resolve("instruments.tsv"));
        assertEquals(3,rows.size());
        assertEquals("c\t2\t300001\tA\tC\t0.1\t0.01\t0.6\t0.02",rows.get(1));
        assertEquals("b\t2\t500001\tT\tG\t0.1\t0.01\t-0.4\t0.03",rows.get(2));
    }

    @Test void pValueTiesPreserveInputOrder() throws Exception {
        Path out = run(INPUT.replace("1e-11","1e-10"),LD,false,0,"");
        var rows = Files.readAllLines(out.resolve("instruments.tsv"));
        assertEquals("a\t2\t100000\tG\tA\t0.2\t0.02\t-0.3\t0.01",rows.get(1));
        assertTrue(Files.readString(out.resolve("selection.tsv")).contains("c\tld\ta"));
    }

    @Test void noPartialFitOrSingleInstrumentSimulation() throws Exception {
        run(INPUT,LD,true,3,"Install R");
        run(HEADER+A,"variant\ta\na\t1\n",true,2,"at least two independent");
        run(HEADER+A.replace("100000","99999"),LD,true,2,"No eligible");
    }

    @Test void rejectAmbiguousSummaryDataBeforeCallingR() throws Exception {
        run(INPUT+A,LD,true,2,"unique SNP");
        run(INPUT.replace("A\tG\t.3","A\tC\t.3"),LD,true,2,"allele pairs");
        run(INPUT.replace("-.2","NaN"),LD,true,2,"finite");
        run(INPUT.replace(".02\tA","0\tA"),LD,true,2,"positive standard errors");
    }

    @Test void rejectBrokenLdBeforeCallingR() throws Exception {
        run(INPUT,LD.replaceFirst("-.1","0"),true,2,"symmetric");
        run(INPUT,LD.replace("b\t1\t.099\t0\n",""),true,2,"Incomplete LD");
        run(INPUT,LD.replace("b\t1\t.099","b\t.99\t.099"),true,2,"unit diagonal");
        run(INPUT,LD.replace("-.1","-.9").replace(".099",".9"),true,2,"positive semidefinite");
    }

    @Test void rejectWeakConvergenceAndInvalidPosteriors() throws Exception {
        var params = new StringBuilder("parameter\trhat\tess_bulk\tess_tail\n");
        for (String p : List.of("alpha","sigma","lp__","beta_a[1]","beta_b[1]","beta_a[2]","beta_b[2]"))
            params.append(p).append("\t1.001\t1100\t1200\n");
        Path parameters = Files.writeString(tmp.resolve("parameters.tsv"),params);
        var chains = new StringBuilder("chain\tdraws\tdivergences\tmax_depth\tebfmi\n");
        for (int i=1;i<=4;i++) chains.append(i).append("\t1000\t0\t5\t.8\n");
        Path sampler = Files.writeString(tmp.resolve("chains.tsv"),chains);
        String results = "parameter\tmean\tsd\tlower95\tmedian\tupper95\nalpha\t.3\t.1\t.1\t.3\t.5\n"
                + "sigma\t.2\t.05\t.1\t.2\t.3\n";
        Path slope = Files.writeString(tmp.resolve("results.tsv"),results);
        MrLocusFit.check(tmp,2,2000);
        for (String s : List.of("1.01\t1100\t1200","1.001\t399\t1200","1.001\t1100\t399")) {
            Files.writeString(parameters,params.toString().replace("1.001\t1100\t1200",s));
            assertThrows(IOException.class, () -> MrLocusFit.check(tmp,2,2000));
        }
        Files.writeString(parameters,params);
        for (String s : List.of("999\t0\t5\t.8","1000\t1\t5\t.8","1000\t0\t12\t.8","1000\t0\t5\t.29")) {
            Files.writeString(sampler,chains.toString().replace("1000\t0\t5\t.8",s));
            assertThrows(IOException.class, () -> MrLocusFit.check(tmp,2,2000));
        }
        Files.writeString(sampler,chains);
        Files.writeString(slope,results.replace("sigma\t.2","sigma\t-.2"));
        assertThrows(IOException.class, () -> MrLocusFit.check(tmp,2,2000));
    }
}
