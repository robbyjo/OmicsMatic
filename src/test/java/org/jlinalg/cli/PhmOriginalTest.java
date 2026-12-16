/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class PhmOriginalTest {
    @TempDir Path temp;

    @Test void transportsSparseFeatureIdsAndOriginalFieldTypes() throws IOException {
        var f = Files.writeString(temp.resolve("g.tsv"),"feature\tA\tB\tbaseline\nfirst\t99\t2\t3\nskip\t0\t0\t0\nlast\t9\t5\t7\n");
        var gz = temp.resolve("g.gz");
        var ids = PhmOriginal.features(f,"B",gz);
        try (var reader = FollowupSupport.textReader(gz)) {
            assertEquals(List.of("1\t0\t2.0\t3.0","2\t0\t0.0\t0.0","3\t0\t5.0\t7.0"),reader.lines().toList());
        }
        var s = Files.writeString(temp.resolve("s.tsv"),"variant\tfeature\tlog_prior\tlog_bf\tpeak\nrs1\tlast\t-2\t0.5\t1\nrs1\tfirst\t-5\t-1\t0\n");
        var sgz = temp.resolve("s.gz");
        var data = PhmOriginal.associations(s,ids,"peak",sgz);
        assertEquals(new PhmOriginal.Data(2,List.of("last","first")),data);
        try (var reader=FollowupSupport.textReader(sgz)) {
            assertEquals(List.of("3\t0.5\t-2.0\t1","1\t-1.0\t-5.0\t0"),reader.lines().toList());
        }
    }

    @Test void rejectsRegroupingDuplicateVariantsAndNonbinaryAtac() throws IOException {
        Path s=temp.resolve("s.tsv"), dest=temp.resolve("hm.gz");
        String head="feature\tvariant\tlog_bf\tlog_prior\tatac\n";
        for (String body:List.of("a\tx\t0\t0\t1\nb\tx\t0\t0\t0\na\ty\t0\t0\t1\n",
                "a\tx\t0\t0\t0\na\tx\t1\t0\t1\n","a\tx\t0\t0\t2\n","z\tx\t0\t0\t1\n","a\tx\tNaN\t0\t1\n")) {
            Files.writeString(s,head+body);
            assertThrows(IOException.class,()->PhmOriginal.associations(s,Map.of("a",1,"b",2),"atac",dest));
        }
    }

    private void write(String name,double... numbers) throws IOException {
        var b=ByteBuffer.allocate(8*numbers.length).order(ByteOrder.nativeOrder());
        for(double n:numbers)b.putDouble(n);
        Files.write(temp.resolve(name),b.array());
    }

    @Test void readsColumnMajorInformationAndOriginalFittedProbabilities() throws IOException {
        write("feature_level.bin",-2,1.5,0.4,4,1,0, 1,2,0, 0,0,3);
        write("variant_level.bin",0.2,3);
        write("Pi1.bin",0.25,0.75);
        Files.writeString(temp.resolve("log.txt"),"Likelihood   : -10.5\nN iterations : 13\n");
        var info=new HashMap<String,Object>();
        var warnings=new ArrayList<String>();
        PhmOriginal.validateResult(temp,temp,"cluster",new PhmOriginal.Data(3,List.of("geneB","geneA")),true,info,warnings);
        var fields=Files.readAllLines(temp.resolve("enrichment.tsv")).get(1).split("\t");
        assertEquals(1.5,Double.parseDouble(fields[1]));
        assertEquals(Math.sqrt(4./7),Double.parseDouble(fields[2]),1e-15);
        assertEquals(List.of("feature\tprobability","geneB\t0.25","geneA\t0.75"),Files.readAllLines(temp.resolve("feature-priors.tsv")));
        assertEquals(13,info.get("signed_iterations"));
        assertTrue(warnings.isEmpty());
    }

    @Test void reflectsPublishedSingularFallbackAndRejectsFailedEm() throws IOException {
        write("feature_level.bin",2,0.4,0.5, 0,0,0, 0,0,0, 0,0,0);
        write("variant_level.bin");write("Pi1.bin",0.9);
        var data=new PhmOriginal.Data(1,List.of("one"));var info=new HashMap<String,Object>();var warnings=new ArrayList<String>();
        Files.writeString(temp.resolve("log.txt"),"Likelihood : 2.1\nN iterations : 12\n");
        PhmOriginal.validateResult(temp,temp,"group",data,false,info,warnings);
        assertTrue(Files.readString(temp.resolve("enrichment.tsv")).contains("group\t0.0\t1.0\t-1.96\t1.96\t1.0\ttrue"));
        assertTrue(warnings.get(0).contains("singular"));
        Files.writeString(temp.resolve("log.txt"),"Likelihood : 2.1\nN iterations : -10001\n");
        assertTrue(assertThrows(IOException.class,()->PhmOriginal.validateResult(temp,temp,"group",data,false,info,warnings))
                .getMessage().contains("nonconvergence"));
    }

    @Test void surfacesOnlyOriginalReportedBayesFactorOverflow() throws IOException {
        Path log = temp.resolve("hm.log");
        var warnings = new ArrayList<String>();
        Files.writeString(log,"Loading table started...\nIteration finished: itr=12\n");
        assertEquals(0L,PhmOriginal.overflowWarnings(log,warnings));
        assertTrue(warnings.isEmpty());
        Files.writeString(log,"Loading table started...Bayes factor is Inf at 1 row.\nBayes factor is Inf at 4 row.\n");
        assertEquals(2L,PhmOriginal.overflowWarnings(log,warnings));
        assertTrue(warnings.get(0).contains("exp(500)"));
    }

    @Test void missingOriginalIsActionable() {
        var e=assertThrows(VariantScoreAnalysis.Unavailable.class,()->PhmOriginal.run(Map.of(),temp,new HashMap<>(),new ArrayList<>()));
        assertTrue(e.getMessage().contains("--executable"));
    }
}
