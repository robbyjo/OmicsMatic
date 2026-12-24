/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

final class PrsCalibrationCliTest {
    @TempDir Path dir;
    private static final List<String> TRAITS=List.of("asthma","ckd","coronary_heart_disease",
            "hypercholesterolemia","breast_cancer","prostate_cancer");
    private static final int N=320, FIRST_SCORE=17, FIRST_CASE=23;
    private static final String PRIVATE_ID="0007328045691";

    // Full column layout in memory. Each input serializer selects only the columns it needs.
    private static String[][] cohort() {
        Random random=new Random(191);
        String[][] data=new String[N][29];
        for (int i=0;i<N;i++) {
            String[] row=data[i];
            // Preserve leading zeroes. The first two IDs represent different people.
            row[0]=i==0 ? PRIVATE_ID : i==1 ? "7328045691" : "000"+(1000+(i*137)%N);
            row[1]=i%37==2 ? "Other" : i%2==0 ? "Female" : "Male";
            for (int j=2;j<FIRST_SCORE;j++) row[j]=Double.toString(random.nextGaussian());
            for (int j=0;j<TRAITS.size();j++) {
                double mean=0.75*j+0.3*Double.parseDouble(row[2+j]);
                row[FIRST_SCORE+j]=Double.toString(mean+random.nextGaussian());
                row[FIRST_CASE+j]=random.nextDouble()<0.35 ? "1" : "0";
            }
        }
        return data;
    }

    private Path table(String[][] data, boolean wide, int cases) throws IOException {
        var text=new StringBuilder("person_id\tsex_at_birth");
        for (int j=1;j<=15;j++) text.append("\tPC").append(j);
        if (wide) for (String trait:TRAITS) text.append('\t').append(trait).append("_pgs_uncalibrated");
        for (int j=0;j<cases;j++) text.append('\t').append(TRAITS.get(j));
        text.append('\n');
        for (String[] row:data) {
            text.append(row[0]);
            for (int j=1;j<(wide ? FIRST_CASE : FIRST_SCORE);j++) text.append('\t').append(row[j]);
            for (int j=0;j<cases;j++) text.append('\t').append(row[FIRST_CASE+j]);
            text.append('\n');
        }
        return Files.writeString(Files.createTempFile(dir,"input",".tsv"),text);
    }

    private static Path csv(Path folder, int trait) {
        return folder.resolve(TRAITS.get(trait)+"_scores.csv");
    }

    private Path separate(String[][] data, int traits) throws IOException {
        Path folder=Files.createTempDirectory(dir,"scores");
        for (int j=0;j<traits;j++) {
            var text=new StringBuilder("s,sum_weights,N_variants\n");
            // Different order for every trait, all different from the covariate table.
            for (int k=0;k<data.length;k++) {
                int i=(data.length-1-k+j*13)%data.length;
                text.append(data[i][0]).append(',').append(data[i][FIRST_SCORE+j]).append(",127\n");
            }
            Files.writeString(csv(folder,j),text);
        }
        return folder;
    }

    private Path run(Path input, Path scores, int expected) throws IOException {
        Path out=dir.resolve("out-"+UUID.randomUUID());
        var args=new ArrayList<>(List.of("calibrate","--input",input.toString(),"--out",out.toString()));
        if (scores!=null) args.addAll(List.of("--score-dir",scores.toString()));
        var bytes=new ByteArrayOutputStream();
        try (var log=new PrintStream(bytes,true,UTF_8)) {
            assertEquals(expected,PrsValidationCli.run(args.toArray(String[]::new),log,log),
                    () -> bytes.toString(UTF_8));
        }
        String status=Files.readString(out.resolve("analysis-status.json")).replaceAll("\\s+","");
        assertTrue(status.contains("\"exit_code\":"+expected),status);
        if (expected!=0) {
            String code=expected==3 ? "SKIP3" : "FAIL2";
            assertTrue(bytes.toString(UTF_8).contains(code));
            assertFalse(bytes.toString(UTF_8).contains(PRIVATE_ID));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(code));
            try (var files=Files.walk(out)) {
                for (Path file:files.filter(Files::isRegularFile).toList()) {
                    assertFalse(file.getFileName().toString().endsWith(".tsv"));
                    assertFalse(Files.readString(file).contains(PRIVATE_ID),file.getFileName().toString());
                }
            }
        } else {
            for (String name:List.of("calibrated.tsv","models.tsv","coefficients.tsv","exclusions.tsv"))
                assertTrue(Files.size(out.resolve(name))>0,name);
        }
        return out;
    }

    private static List<String> results(Path out, String[][] expected) throws IOException {
        List<String> lines=Files.readAllLines(out.resolve("calibrated.tsv"));
        assertEquals("person_id\tasthma_pgs\tckd_pgs\tcoronary_heart_disease_pgs\t"
                +"hypercholesterolemia_pgs\tbreast_cancer_pgs\tprostate_cancer_pgs",lines.get(0));
        assertEquals(expected.length+1,lines.size());
        for (int i=0;i<expected.length;i++) {
            String[] fields=lines.get(i+1).split("\t",-1);
            assertEquals(7,fields.length);
            assertEquals(expected[i][0],fields[0]);
            String sex=expected[i][1];
            for (int j=1;j<=6;j++) {
                if ((j==5 && !sex.equals("Female")) || (j==6 && !sex.equals("Male")))
                    assertEquals("NA",fields[j]);
                else assertTrue(Double.isFinite(Double.parseDouble(fields[j])));
            }
        }
        return lines;
    }

    @Test void missingScoresAndAllFifteenPcsExcludeBeforeSexMasking() throws IOException {
        String[][] data=cohort();
        for (int j=0;j<15;j++) data[10+j][2+j]="NA";
        // Includes a male missing the breast score and a female missing the prostate score.
        for (int j=0;j<6;j++) data[25+j][FIRST_SCORE+j]="NA";
        String[][] keep=Arrays.stream(data).filter(r -> !Arrays.asList(r).contains("NA")).toArray(String[][]::new);
        assertEquals(N-21,keep.length);
        Path actual=run(table(data,true,0),null,0);
        Path reference=run(table(keep,true,0),null,0);
        assertEquals(results(reference,keep),results(actual,keep));
        assertFalse(Files.exists(actual.resolve("deciles.tsv")));
    }

    @Test void missingPhenotypesDoNotChangeFittedScoresOrRoster() throws IOException {
        String[][] data=cohort();
        Arrays.fill(data[0],FIRST_CASE,FIRST_CASE+6,"NA");
        data[1][FIRST_CASE+5]="NA";
        Path withCases=run(table(data,true,6),null,0);
        Path alone=run(table(data,true,0),null,0);
        assertEquals(results(alone,data),results(withCases,data));
        assertTrue(Files.readAllLines(withCases.resolve("deciles.tsv")).size()>1);
        assertFalse(Files.exists(alone.resolve("deciles.tsv")));
    }

    @Test void independentlyReorderedScoreFilesMatchWideInputAndUnmatchedRowsDrop() throws IOException {
        String[][] data=cohort();
        Path input=table(data,false,6), folder=separate(data,6);
        Path joined=run(input,folder,0);
        Path wide=run(table(data,true,6),null,0);
        assertEquals(results(wide,data),results(joined,data));
        assertEquals(Files.readAllLines(wide.resolve("deciles.tsv")),Files.readAllLines(joined.resolve("deciles.tsv")));
        // The first participant is female. Her absent prostate score still removes her from all fits.
        Path file=csv(folder,5);
        var rows=Files.readAllLines(file);
        assertTrue(rows.removeIf(r -> r.startsWith(PRIVATE_ID+",")));
        Files.write(file,rows);
        data[0][FIRST_SCORE+5]="NA";
        String[][] keep=Arrays.copyOfRange(data,1,N);
        assertEquals(results(run(table(data,true,6),null,0),keep),results(run(input,folder,0),keep));
    }

    @Test void duplicateCohortAndScoreIdsFailWithoutLeakingIdentifiers() throws IOException {
        String[][] data=cohort();
        Path input=table(data,false,0), folder=separate(data,6);
        Path file=csv(folder,5);
        Files.writeString(file,Files.readString(file)+PRIVATE_ID+",0.5,127\n");
        run(input,folder,2);
        data[N-1][0]=PRIVATE_ID;
        run(table(data,true,0),null,2);
    }

    @Test void incompleteCasePanelsAndNonBinaryValuesFail() throws IOException {
        String[][] data=cohort();
        run(table(data,true,5),null,2);
        data[0][FIRST_CASE]="2";
        run(table(data,true,6),null,2);
    }

    @Test void malformedScoresAndScoreFileSchemaFail() throws IOException {
        String[][] data=cohort();
        Path input=table(data,false,0), folder=separate(data,6);
        Path file=csv(folder,0);
        Files.writeString(file,Files.readString(file).replace("sum_weights","score"));
        run(input,folder,2);
        data[0][FIRST_SCORE]="not_numeric";
        run(table(data,true,0),null,2);
    }

    @Test void missingCohortOrRequiredScoreFileSkips() throws IOException {
        run(dir.resolve("absent.tsv"),null,3);
        String[][] data=cohort();
        run(table(data,false,0),separate(data,5),3);
    }
}
