/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

class HumanPrecursorsTest {
    @TempDir Path dir;
    private static final String HEADER="index\tspectrum\tcharge\tobserved_mass\n";
    private static final String SIMPLE=">one\nAAAAAAK\n";
    private static final double BASE=572.328212; // 6 Ala + Lys + water
    private static final double ISOTOPE=1.0033548378;

    private Path write(String name,String text) throws IOException {
        Path file=dir.resolve(name);
        if (name.endsWith(".gz")) {
            try (var stream=new GZIPOutputStream(Files.newOutputStream(file))) {
                stream.write(text.getBytes(StandardCharsets.UTF_8));
            }
        } else Files.writeString(file,text);
        return file;
    }

    private String queries(double... masses) {
        var text=new StringBuilder(HEADER);
        for (int i=0;i<masses.length;i++)
            text.append(i+1).append("\tscan.").append(i+1).append("\t2\t").append(masses[i]).append('\n');
        return text.toString();
    }

    private Path run(int code,Path query,Path database,String... options) throws Exception {
        Path out=dir.resolve("out");
        var args=new ArrayList<>(List.of("--queries",query.toString(),"--fasta",database.toString(),"--out",out.toString()));
        args.addAll(List.of(options));
        assertEquals(code,HumanPrecursorsCli.run(args.toArray(String[]::new)));
        if (code==0) {
            assertTrue(Files.isRegularFile(out.resolve("analysis-status.json")));
            assertTrue(Files.isRegularFile(out.resolve("WARNINGS.md")));
            assertEquals(args.contains("--emit-candidates"),Files.exists(out.resolve("candidates.tsv")));
        } else {
            for (var name:List.of("matches.tsv","candidates.tsv","summary.tsv"))
                assertFalse(Files.exists(out.resolve(name)),name);
            if (Files.exists(out.resolve("WARNINGS.md")))
                assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(code==3?"SKIP3":"FAIL2"));
        }
        return out;
    }

    private Path search(String fasta,double... masses) throws Exception {
        return run(0,write("query.tsv",queries(masses)),write("db.fasta",fasta),"--emit-candidates");
    }

    private List<Map<String,String>> rows(Path out,String name) throws IOException {
        var lines=Files.readAllLines(out.resolve(name+".tsv"));
        String[] keys=lines.get(0).split("\t",-1);
        var result=new ArrayList<Map<String,String>>();
        for (int i=1;i<lines.size();i++) {
            String[] fields=lines.get(i).split("\t",-1);
            assertEquals(keys.length,fields.length);
            var row=new HashMap<String,String>();
            for (int j=0;j<fields.length;j++) assertNull(row.put(keys[j],fields[j]));
            result.add(row);
        }
        return result;
    }

    private void targets(Path out,int... expected) throws IOException {
        var hits=rows(out,"matches");
        assertEquals(expected.length,hits.size());
        var seen=new HashSet<Integer>();
        for (var hit:hits) {
            int index=Integer.parseInt(hit.get("index"));
            assertTrue(seen.add(index));
            assertEquals(expected[index-1],Integer.parseInt(hit.get("target_candidates")),"query "+index);
            assertEquals("0",hit.get("decoy_candidates"));
        }
    }

    @Test void countsEachProteinPositionAndSeparatesDecoysInGzipInputs() throws Exception {
        var db=write("db.fasta.gz",">one description\nAAAAAAK\nAAAAAAK\n>two\nAAAAAAK\n>rev_one\nAAAAAAK\n");
        var out=run(0,write("query.tsv.gz",queries(BASE)),db,"--emit-candidates");
        var hit=rows(out,"matches").get(0);
        assertEquals("3",hit.get("target_candidates"));
        assertEquals("1",hit.get("decoy_candidates"));
        var sites=rows(out,"candidates");
        assertEquals(4,sites.size());
        var positions=new TreeSet<String>();
        for (var site:sites) {
            assertEquals("AAAAAAK",site.get("peptide"));
            positions.add(site.get("protein")+"/"+site.get("start")+"/"+site.get("end"));
        }
        assertEquals(Set.of("one/1/7","one/8/14","two/1/7","rev_one/1/7"),positions);
    }

    @Test void cleavesBeforeProlineAndAllowsAtMostTwoMissedCuts() throws Exception {
        // Four adjacent products. Test the second, adjacent pair, triple and entire protein.
        var out=search(">one\nAAAAAAKPAAAAARVVVVVVKGGGGGGGR\n",
                626.350010,1180.667657,1903.173104,2458.424463,626.350010+42.010600);
        targets(out,1,1,1,0,0);
        var hit=rows(out,"candidates").stream().filter(r->r.get("index").equals("1")).findFirst().orElseThrow();
        assertEquals("PAAAAAR",hit.get("peptide"));
        assertEquals("8",hit.get("start"));
        assertEquals("14",hit.get("end"));
    }

    @Test void clippingAndAcetylationApplyOnlyAtTheProteinStart() throws Exception {
        var out=search(">one\nMAAAAAAKMVVVVVVK\n",703.368697,BASE,BASE+42.010600,
                703.368697+42.010600,871.556497,740.516012,871.556497+42.010600);
        targets(out,1,1,1,1,1,0,0);
        var clipped=rows(out,"candidates").stream().filter(r->r.get("index").equals("3")).findFirst().orElseThrow();
        assertEquals("2",clipped.get("start"));
        assertEquals("8",clipped.get("end"));
        assertEquals("1",clipped.get("acetyl"));
    }

    @Test void oxidationLocalizationsShareOneGroupAndAcetylationConsumesOneSlot() throws Exception {
        double m=752.338325,oxidation=15.994900,acetyl=42.010600;
        var out=search(">one\nMMMAAAK\n",m,m+oxidation,m+2*oxidation,m+3*oxidation,
                m+acetyl+2*oxidation,m+acetyl+3*oxidation);
        targets(out,1,1,1,1,1,0);
        var groups=rows(out,"candidates");
        assertEquals(5,groups.size());
        for (var group:groups) {
            int i=Integer.parseInt(group.get("index"));
            int n=i==5?2:i-1;
            assertEquals(n,Integer.parseInt(group.get("oxidations")));
            assertEquals(i==5?"1":"0",group.get("acetyl"));
            assertEquals(n==1 || n==2?"3":"1",group.get("localizations"));
        }
    }

    @Test void fixedCarbamidomethylationAndSelenocysteineMass() throws Exception {
        // AAAACCK includes 2 x (103.009185 + 57.021460). AAAAAUK includes U at 150.953630.
        var out=search(">cys\nAAAACCK\n>sec\nAAAAAUK\n",750.315274,750.315274-57.021460,652.244728);
        targets(out,1,0,1);
        for (var row:rows(out,"candidates"))
            assertEquals(row.get("protein").equals("cys")?750.315274:652.244728,
                    Double.parseDouble(row.get("calculated_mass")),1e-8);
    }

    @Test void isotopeOffsetsUseNeutralMassAndSignedPpm() throws Exception {
        var out=search(SIMPLE,BASE+2*ISOTOPE-BASE*19.9e-6,BASE+ISOTOPE+BASE*19.9e-6,
                BASE+3*ISOTOPE,BASE-ISOTOPE,BASE+BASE*20.1e-6,BASE-BASE*20.1e-6);
        targets(out,1,1,0,0,0,0);
        var sites=rows(out,"candidates");
        assertEquals(2,sites.size());
        for (var site:sites) {
            boolean first=site.get("index").equals("1");
            assertEquals(first?"2":"1",site.get("isotope"));
            assertEquals(first?-19.9:19.9,Double.parseDouble(site.get("error_ppm")),1e-6);
        }
    }

    @Test void repeatedMassForDifferentChargesRetainsBothQueries() throws Exception {
        var input=HEADER+"31\tlow\t2\t"+BASE+"\n8\thigh\t5\t"+BASE+"\n";
        var out=run(0,write("queries",input),write("database",SIMPLE));
        var hits=rows(out,"matches");
        assertEquals(2,hits.size());
        var fields=new HashSet<String>();
        for (var hit:hits) {
            assertEquals("1",hit.get("target_candidates"));
            fields.add(hit.get("index")+"/"+hit.get("spectrum")+"/"+hit.get("charge"));
        }
        assertEquals(Set.of("31/low/2","8/high/5"),fields);
    }

    @Test void selectableWindowAndIsotopeSet() throws Exception {
        var q=write("queries",queries(BASE*1.000009,BASE*1.000011,BASE+ISOTOPE));
        targets(run(0,q,write("database",SIMPLE),"--ppm","10","--isotopes","0"),1,0,0);
    }

    @Test void lengthAndMassBoundsIncludeTheFiftyResidueCTerminus() throws Exception {
        var fasta=">short\nAAAAAK\n>light\nGGGGGGG\n>long\n"+"A".repeat(51)+"\n>upper\n"+"A".repeat(50)
                +"\n>heavy\n"+"W".repeat(27)+"\n";
        var out=search(fasta,501.291098,417.160813,3640.903379,3569.866265,5042.152016);
        targets(out,0,0,0,1,0);
    }

    @Test void ambiguousResiduesDoNotShiftDownstreamPositions() throws Exception {
        var out=search(">one\nAAAXAAKAAABAAKAAAZAAKAAAAAAK\n",BASE);
        targets(out,1);
        assertEquals("22",rows(out,"candidates").get(0).get("start"));
    }

    @Test void emptyWindowIsExplicit() throws Exception {
        var out=run(0,write("queries",queries(1861.123)),write("database",SIMPLE));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("NO_RESULT"));
        targets(out,0);
    }

    @ParameterizedTest
    @ValueSource(strings={"1\tother\t2\t572","2\tscan.1\t2\t572","0\tzero\t2\t572",
            "2\tother\t0\t572","2\tother\t2\tNaN","2\tother\t2\tInfinity","2\tother\t2\t-1","2\tother\t2"})
    void rejectsMalformedOrDuplicateQueries(String row) throws Exception {
        run(2,write("q",queries(BASE)+row+"\n"),write("db",SIMPLE),"--emit-candidates");
    }

    @ParameterizedTest
    @ValueSource(strings={"AAAAAAK\n",">one\nAAA3AAK\n",SIMPLE+">one\nAAAAAAK\n"})
    void rejectsMalformedDatabaseWithoutPartialTables(String fasta) throws Exception {
        run(2,write("q",queries(BASE)),write("db",fasta),"--emit-candidates");
    }

    @Test void missingDatabaseSkips() throws Exception {
        run(3,write("q",queries(BASE)),dir.resolve("absent.fasta"));
    }
    @Test void missingQueriesSkip() throws Exception {
        run(3,dir.resolve("absent.tsv"),write("db",SIMPLE));
    }
    @Test void unknownOptionFails() throws Exception {
        run(2,write("q",queries(BASE)),write("db",SIMPLE),"--bogus","1");
    }
    @Test void existingOutputIsPreserved() throws Exception {
        Path out=Files.createDirectory(dir.resolve("out"));
        var marker=Files.writeString(out.resolve("untouched"),"original");
        run(2,write("q",queries(BASE)),write("db",SIMPLE));
        assertEquals("original",Files.readString(marker));
        assertFalse(Files.exists(out.resolve("WARNINGS.md")));
    }
}
