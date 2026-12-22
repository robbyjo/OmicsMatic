/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.math.BigDecimal;
import java.nio.file.Files;
import java.nio.file.Path;
import java.sql.Connection;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

final class MetabolicClppTest {
    @TempDir Path dir;
    private static final String A = "1_15_T_C", B = "1_20_C_G", C = "1_23_A_T";
    private static final String ONE = "Lactate_chr1:1-40_L1", TWO = "Lactate_chr1:1-40_L2";
    private static final String PAIRS = "trait cs_id study_id study_locus_id method lead shared clpp "
            + "alpha_clpp clpp95 clpp99 passes alpha_passes";

    private static String left(String cs,String variant,String pip,String alpha) {
        String index = cs.substring(cs.lastIndexOf('_')+1);
        String[] v = variant.split("_");
        StringBuilder sql = new StringBuilder("SELECT '" + cs.split("_")[0] + "' AS molecular_trait_id,"
                + "'chr1:1-40' AS region,'" + cs + "' AS cs_id,'" + index + "' AS cs_index,"
                + "'" + variant + "' AS \"variant\",'1' AS chromosome," + v[1] + "::DOUBLE AS position,"
                + "'" + v[2] + "' AS ref,'" + v[3] + "' AS alt," + pip + "::DOUBLE AS pip");
        for (int i=1;i<=10;i++) {
            sql.append(",").append(index.equals("L"+i) ? alpha : "0").append("::DOUBLE AS alpha").append(i);
        }
        return sql.toString();
    }

    private static String member(String variant,String probability,boolean in95,boolean in99) {
        return "struct_pack(variantId := '" + variant + "',posteriorProbability := " + probability
                + "::DOUBLE,is95CredibleSet := " + in95 + ",is99CredibleSet := " + in99 + ")";
    }

    private static String right(String id,String lead,String... members) {
        return "SELECT 'gwas' AS studyType,'GCST000123' AS studyId,'" + id + "' AS studyLocusId,"
                + "'PICS' AS finemappingMethod,'" + lead + "' AS variantId,["
                + String.join(",",members) + "] AS locus";
    }

    private static final String LEFT = left(ONE,A,"0.2","0.18");
    private static final String MEMBER = member(A,"0.2",true,true);
    private static final String RIGHT = right("001",A,MEMBER);

    private static void parquet(Connection con, Path path, String sql) throws Exception {
        try (var st = con.createStatement()) {
            st.execute("COPY (" + sql + ") TO " + GtexParquet.literal(path.toString()) + " (FORMAT PARQUET)");
        }
    }

    private Path run(int expected,String left,String right,String ids,String... options) throws Exception {
        Path folder = Files.createTempDirectory(dir,"R042 test ");
        Path metabolic = folder.resolve("metabolic.parquet"), targets = folder.resolve("ot.parquet");
        Path selected = folder.resolve("ids.tsv.gz"), out = folder.resolve("results");
        try (var con = GtexParquet.open()) {
            parquet(con,metabolic,left);
            if (right!=null) parquet(con,targets,right);
        }
        try (var stream = new GZIPOutputStream(Files.newOutputStream(selected))) {
            stream.write(("cs_id\n"+ids+"\n").getBytes(UTF_8));
        }
        var args = new ArrayList<>(List.of("coloc-clpp","metabolic","--metabolic",metabolic.toString(),
                "--sets",selected.toString(),"--open-targets",targets.toString(),"--scope","subset",
                "--trait","Lactate","--out",out.toString(),"--no-config","--no-log"));
        args.addAll(List.of(options));
        var buffer = new ByteArrayOutputStream();
        try (var log = new PrintStream(buffer,true,UTF_8)) {
            assertEquals(expected,JLinAlgCli.run(args.toArray(String[]::new),log,log),buffer.toString(UTF_8));
        }
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":"+expected));
        assertTrue(Files.isRegularFile(out.resolve("WARNINGS.md")));
        for (String name : List.of("pairs","contributions","signals"))
            assertEquals(expected==0,Files.exists(out.resolve(name+".tsv")));
        if (expected!=0) assertTrue(buffer.toString(UTF_8).contains(expected==3 ? "SKIP3" : "FAIL2"));
        return out;
    }

    private static List<Map<String,String>> rows(Path out,String name) throws Exception {
        var lines = Files.readAllLines(out.resolve(name+".tsv"));
        String[] header = lines.get(0).split("\t");
        if (name.equals("pairs")) assertEquals(PAIRS,String.join(" ",header));
        var result = new ArrayList<Map<String,String>>();
        for (int i=1;i<lines.size();i++) {
            String[] values = lines.get(i).split("\t",-1);
            assertEquals(header.length,values.length);
            var row = new LinkedHashMap<String,String>();
            for (int j=0;j<values.length;j++) row.put(header[j],values[j]);
            result.add(row);
        }
        return result;
    }

    private static void decimal(String expected,Map<String,String> row,String column) {
        assertEquals(0,new BigDecimal(expected).compareTo(new BigDecimal(row.get(column))),column+" in "+row);
    }

    @Test void exactBoundaryIsExcludedForBothPosteriorDefinitions() throws Exception {
        String other = left(TWO,A,"0.21","0.2");
        Path out = run(0,LEFT+" UNION ALL "+other,RIGHT,ONE+"\n"+TWO);
        var pairs = rows(out,"pairs");
        assertEquals(2,pairs.size());
        var first = pairs.get(0);
        assertEquals(TWO,first.get("cs_id"));
        assertEquals("001",first.get("study_locus_id"));
        decimal("0.042",first,"clpp");
        decimal("0.04",first,"alpha_clpp");
        assertEquals("true",first.get("passes"));
        assertEquals("false",first.get("alpha_passes"));
        assertEquals(ONE,pairs.get(1).get("cs_id"));
        decimal("0.04",pairs.get(1),"clpp");
        assertEquals("false",pairs.get(1).get("passes"));
    }

    @Test void sumsAllProductsAndMasksWithoutRenormalization() throws Exception {
        String left = String.join(" UNION ALL ",left(TWO,B,"0.2","0.15"),left(TWO,A,"0.4","0.3"),
                left(TWO,C,"0.1","0.05"));
        String right = right("locus",A,member(C,"0.1",false,false),
                member(A,"0.6",true,true),member(B,"0.3",false,true));
        Path out = run(0,left,right,TWO);
        var pairs = rows(out,"pairs");
        assertEquals(1,pairs.size());
        var p = pairs.get(0);
        assertEquals("3",p.get("shared"));
        decimal("0.31",p,"clpp");
        decimal("0.23",p,"alpha_clpp");
        decimal("0.24",p,"clpp95");
        decimal("0.30",p,"clpp99");
        assertEquals("true",p.get("alpha_passes"));
        var contributions = rows(out,"contributions");
        assertEquals(3,contributions.size());
        var term = contributions.stream().filter(r -> B.equals(r.get("variant"))).findFirst().orElseThrow();
        decimal("0.06",term,"product");
        decimal("0.045",term,"alpha_product");
        var s = rows(out,"signals").get(0);
        assertEquals("3",s.get("members"));
        assertEquals("1",s.get("passing"));
        decimal("0.4",s,"max_pip");
    }

    @Test void exactSelectionAndStudyTypeFilterKeepDistinctGwasSets() throws Exception {
        String sugar = "Glucose_chr1:1-40_L1";
        String left = String.join(" UNION ALL ",LEFT,left(TWO,A,"0.3","0.2"),left(sugar,A,"1","1"));
        String right = String.join(" UNION ALL ",RIGHT,right("002",A,member(A,"1",true,true)),
                right("003",A,MEMBER).replace("'gwas'","'eqtl'"));
        Path out = run(0,left,right,ONE+"\n"+TWO+"\n"+sugar,"--only",TWO);
        var pairs = rows(out,"pairs");
        assertEquals(2,pairs.size());
        assertEquals(List.of("002","001"),pairs.stream().map(r -> r.get("study_locus_id")).toList());
        assertTrue(pairs.stream().allMatch(r -> TWO.equals(r.get("cs_id"))));
        assertEquals("2",rows(out,"signals").get(0).get("pairs"));
    }

    @Test void idListExcludesUnlistedSignals() throws Exception {
        String left = LEFT+" UNION ALL "+left(TWO,A,"1","1");
        Path out = run(0,left,RIGHT,ONE);
        var signals = rows(out,"signals");
        assertEquals(1,signals.size());
        assertEquals(ONE,signals.get(0).get("cs_id"));
    }

    @Test void alleleReversalAndAbsentOverlapAreReported() throws Exception {
        String flip = "1_15_C_T";
        Path out = run(0,LEFT,right("001",flip,member(flip,"0.7",true,true),member(B,"0.3",true,true)),ONE);
        assertTrue(rows(out,"pairs").isEmpty());
        assertTrue(rows(out,"contributions").isEmpty());
        var signal = rows(out,"signals").get(0);
        assertEquals("0",signal.get("pairs"));
        assertEquals("0",signal.get("passing"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("no shared"));
    }

    @Test void missingSelectionsFail() throws Exception {
        run(2,LEFT,RIGHT,TWO);
        run(2,LEFT,RIGHT,ONE,"--only",ONE+","+TWO);
    }

    @Test void duplicateIdsAndMembersFail() throws Exception {
        run(2,LEFT,RIGHT,ONE+"\n"+ONE);
        run(2,LEFT+" UNION ALL "+LEFT,RIGHT,ONE);
        run(2,LEFT,right("001",A,MEMBER,MEMBER),ONE);
    }

    @Test void invalidPosteriorOrComponentFails() throws Exception {
        run(2,left(ONE,A,"1.2","0.1"),RIGHT,ONE);
        run(2,left(ONE,A,"0.1","-0.1"),RIGHT,ONE);
        run(2,LEFT,right("001",A,member(A,"1.1",true,true)),ONE);
        run(2,LEFT.replace("'L1' AS cs_index","'L11' AS cs_index"),RIGHT,ONE);
    }

    @Test void incompatibleCredibleFlagsFail() throws Exception {
        run(2,LEFT,right("001",A,member(A,"0.2",true,false)),ONE);
    }

    @Test void missingOpenTargetsFileIsSkipped() throws Exception {
        run(3,LEFT,null,ONE);
    }

    @Test void rejectsComponentMismatch() throws Exception {
        run(2,LEFT.replace("'L1' AS cs_index","'L2' AS cs_index"),RIGHT,ONE);
    }

    @Test void sharedMemberCountsForEachComponent() throws Exception {
        Path out = run(0,LEFT+" UNION ALL "+left(TWO,A,"0.7","0.6"),RIGHT,ONE+"\n"+TWO);
        assertEquals(2,rows(out,"pairs").size());
        assertEquals(List.of(TWO,ONE),rows(out,"pairs").stream().map(r -> r.get("cs_id")).toList());
        assertEquals(2,rows(out,"contributions").size());
    }
}
