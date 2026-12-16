/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class PeacokOriginalTest {
    @TempDir Path temp;

    private Map<String,String> options() throws IOException {
        Path f = Files.writeString(temp.resolve("input.tsv"),"y\tg\tx\n1\t0\t3\n0\t1\t5\n");
        return new HashMap<>(Map.of("input",f.toString(),"outcome","y","genotype","g","family","binary"));
    }

    private void run(Map<String,String> opt) throws Exception {
        PeacokOriginal.run(opt,temp,new HashMap<>(),new ArrayList<>());
    }

    @Test void missingPinnedReleaseAndLibraryHaveRestoreActions() throws IOException {
        var opt = options();
        opt.put("expected-version","1.1.3");
        assertTrue(assertThrows(VariantScoreAnalysis.Unavailable.class,()->run(opt)).getMessage().contains("1.1.3"));
        opt.remove("expected-version"); opt.put("r-library",temp.resolve("missing").toString());
        assertThrows(VariantScoreAnalysis.Unavailable.class,()->run(opt));
    }

    @Test void distinctNumericalTermsAndBinaryMatchingAreRequired() throws IOException {
        var opt=options();
        opt.put("covariates","g,x");
        assertThrows(IOException.class,()->run(opt));
        opt.remove("covariates"); opt.put("seed","4");
        assertThrows(IOException.class,()->run(opt));
        opt.put("family","continuous"); opt.put("sex","x");
        assertThrows(IOException.class,()->run(opt));
        opt.put("family","binary"); opt.put("matching-alpha","0");
        assertThrows(IOException.class,()->run(opt));
        assertFalse(Files.exists(temp.resolve("association.tsv")));
    }

    @Test void missingExecutableClearsPrivateWorker() throws IOException {
        var opt=options();
        opt.put("rscript",temp.resolve("absent-Rscript").toString());
        assertThrows(VariantScoreAnalysis.Unavailable.class,()->run(opt));
        try (var paths=Files.list(temp)) {
            assertFalse(paths.anyMatch(path->path.getFileName().toString().startsWith("peacok-r-")));
        }
        assertFalse(Files.exists(temp.resolve("association.tsv")));
    }

    @Test void originalCountAndProbabilityDiagnostics() throws IOException {
        Path f=temp.resolve("result.tsv");
        String h="nSamples\tnCases\tnControls\tp\tbeta\tlower\tupper\tse\tMedCases\tMedControls\n";
        Files.writeString(f,h+"10\t3\t7\t0.3\t1.2\tNA\tNA\t0.9\t0\t1\n");
        PeacokOriginal.checkResult(f,10);
        assertThrows(IOException.class,()->PeacokOriginal.checkResult(f,9));
        Files.writeString(f,h+"10\t3\t7\tNA\tNA\tNA\tNA\tNA\t0\t1\n");
        assertThrows(IOException.class,()->PeacokOriginal.checkResult(f,10));
    }

    @Test void parseExposesOnlyPublishedInclusionModes() throws IOException {
        var opt=options();
        opt.put("indicator","BAD");
        assertThrows(IOException.class,()->PeacokOriginal.parse(opt,temp,new HashMap<>(),new ArrayList<>()));
        opt.put("indicator","ALL"); opt.put("field","41202"); opt.put("dictionary",temp.resolve("missing").toString());
        assertThrows(VariantScoreAnalysis.Unavailable.class,()->PeacokOriginal.parse(opt,temp,new HashMap<>(),new ArrayList<>()));
        assertFalse(Files.exists(temp.resolve("phenotypes.tsv")));
    }

    @Test void verifiesAllOriginalPhenotypesAgainstTheirOwnDenominators() throws IOException {
        Files.writeString(temp.resolve("phenotypes.tsv"),"userID\t41202#A\t41202#B\n001\t1\tNA\n002\t0\t1\n");
        Path counts=temp.resolve("counts.tsv");
        String header="phenotype\tcases\tcontrols\tmissing\n";
        Files.writeString(counts,header+"41202#A\t1\t1\t0\n41202#B\t1\t0\t1\n");
        PeacokOriginal.checkCounts(temp,2,2);
        Files.writeString(counts,header+"41202#A\t1\t1\t0\n41202#B\t1\t1\t0\n");
        assertThrows(IOException.class,()->PeacokOriginal.checkCounts(temp,2,2));
        Files.writeString(temp.resolve("phenotypes.tsv"),"userID\n001\n002\n");
        Files.writeString(counts,header);
        PeacokOriginal.checkCounts(temp,2,0);
    }
}
