/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class GgdistStudyValuesTest {
    @TempDir Path temp;
    private static final String HEADER="chr\tstart\tend\tTargetGene\tdistance\tclass\tE2G.Score.qnorm\n";
    private Path manifest() throws Exception {
        String a = "1\t10\t30\tB\t900.0\tdistal\t0.177\n";
        String b = "1\t10\t30\tA\t550.0\tdistal\t0.177\n";
        String c = "1\t22\t31\tB\t800.0\tdistal\t0.200\n";
        Files.writeString(temp.resolve("p.tsv"),HEADER+a+a+b+c+"1\t60\t70\tX\t1500\tpromoter\t0.21\n"
                +"1\t44\t50\tD\t2000\tdistal\t0.174\n1\t50\t55\tY\t1000\tdistal\tNA\n");
        return Files.writeString(temp.resolve("manifest.tsv"),"dataset\tbiosample\tmodel\tfile\n"
                +"PBMC9\tB\tmultiome_powerlaw_v3\tp.tsv\nPBMC9\tB\tscATAC_powerlaw_v3\tp.tsv\n"
                +"BMMC22\tBMMC22_ID2_hi_myeloid_prog\tscATAC_powerlaw_v3\tabsent\n"
                +"Other\tX\tscATAC_powerlaw_v3\tabsent\n");
    }
    private List<String> values(Path file,String metric) throws Exception {
        Path dir = Files.createDirectory(temp.resolve(metric));
        GgdistStudyValues.run(Map.of("manifest",file.toString(),"metric",metric),dir,new HashMap<>(),new ArrayList<>());
        return Files.readAllLines(dir.resolve("values.tsv")).stream().skip(1)
                .map(l->l.substring(l.lastIndexOf('\t')+1)).toList();
    }
    @Test void filtersModelsAndPromotersBeforePerBiosampleDistinct() throws Exception {
        Path file = manifest();
        assertEquals(List.of("900.0","550.0","800.0","900.0","550.0","800.0","2000.0"),values(file,"dist_to_tss"));
        assertEquals(List.of("20","9","20","9","6"),values(file,"enh_region_size"));
        assertEquals(List.of("1","2","1","2","1"),values(file,"num_enh_per_gene"));
        assertEquals(List.of("2","1","2","1","1"),values(file,"num_gene_per_enh"));
        assertEquals(Math.log10(900),Double.parseDouble(values(file,"log10_dist_to_tss").get(0)),1e-15);
    }
    @Test void missingSelectedPredictionSkipsAndRollsBackAllPartialProducts() throws Exception {
        Path file=manifest();
        Files.writeString(file,"Islets\tBeta\tmultiome_powerlaw_v3\tmissing.tsv\n",java.nio.file.StandardOpenOption.APPEND);
        Path result=temp.resolve("unavailable");
        assertEquals(3,GgdistCli.run(new String[]{"study-values","--manifest",file.toString(),"--out",result.toString()},System.out,System.err));
        assertFalse(Files.exists(result.resolve("values.tsv")));
        assertTrue(Files.readString(result.resolve("WARNINGS.md")).contains("Beta"));
    }
}
