/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.apache.commons.csv.CSVFormat;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

final class AouPrsCliTest {
    @TempDir Path dir;
    private static final List<String> TRAITS=List.of("asthma","ckd","coronary_heart_disease",
            "hypercholesterolemia","breast_cancer","prostate_cancer");
    private static final String PRIVATE_ID="0007328045691";
    private static final List<String> IDS=List.of(PRIVATE_ID,"7328045691","003","220");
    private static final String HEADER="##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422>\n"
            +"##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
            +"##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read depth\">\n"
            +"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"+String.join("\t",IDS)+"\n";
    private static final String FIRST="chr1\t101\trs101\tA\tC\t.\tPASS\t.\tGT:DP\t0/0:9\t0/1:8\t1|1:7\t./.:.\n";
    private static final String SECOND="chr1\t102\trs102\tT\tG\t.\tPASS\t.\tGT\t0/0\t1|0\t1/1\t./.\n";
    private static final String WEIGHTS="variant_id,weight,contig,position,effect_allele,noneffect_allele\n";
    private static final String ALT="rs101,2.5,chr1,101,C,A\n";
    private static final String REF="rs102,-0.5,chr1,102,T,G\n";
    private static final String LOCAL_HEADER=HEADER.replace("#CHROM",
            "##FORMAT=<ID=LGT,Number=1,Type=String,Description=\"Local genotype\">\n"
            +"##FORMAT=<ID=LA,Number=.,Type=Integer,Description=\"Global allele indices\">\n#CHROM");
    private static final String MULTI="chr1\t101\trs101\tA\tC,G\t.\tPASS\t.\t";

    private Path vcf(String text, boolean gzip) throws IOException {
        if (!gzip) return Files.writeString(dir.resolve("study.vcf"),text);
        Path file=dir.resolve("study.vcf.gz");
        try (var out=new GZIPOutputStream(Files.newOutputStream(file))) {
            out.write(text.getBytes(UTF_8));
        }
        return file;
    }

    private Path run(Path input, String mode, int code, String... options) throws IOException {
        Path out=dir.resolve("out-"+UUID.randomUUID());
        var args=new ArrayList<>(List.of("aouprs","--vcf",input.toString(),"--mode",mode,
                "--assembly","GRCh38","--out",out.toString()));
        args.addAll(List.of(options));
        var bytes=new ByteArrayOutputStream();
        try (var log=new PrintStream(bytes,true,UTF_8)) {
            assertEquals(code,PrsValidationCli.run(args.toArray(String[]::new),log,log),
                    () -> bytes.toString(UTF_8));
        }
        String status=Files.readString(out.resolve("analysis-status.json")).replaceAll("\\s+","");
        assertTrue(status.contains("\"exit_code\":"+code),status);
        if (code==0) {
            assertTrue(Files.readAllLines(out.resolve("coverage.tsv")).size()>1);
        } else {
            String tag=code==3 ? "SKIP3" : "FAIL2";
            assertTrue(bytes.toString(UTF_8).contains(tag));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(tag));
            assertFalse(bytes.toString(UTF_8).contains(PRIVATE_ID));
            try (var files=Files.walk(out)) {
                for (Path file:files.filter(Files::isRegularFile).toList()) {
                    String name=file.getFileName().toString();
                    assertFalse(name.endsWith(".tsv") || name.endsWith(".csv"),name);
                    assertFalse(Files.readString(file).contains(PRIVATE_ID),name);
                }
            }
        }
        return out;
    }

    private Path single(Path input, String mode, String rows, int code) throws IOException {
        Path file=Files.writeString(dir.resolve("weights.csv"),WEIGHTS+rows);
        return run(input,mode,code,"--trait","asthma","--weights",file.toString());
    }

    private static void check(Path out, String trait, double[] sums, int... counts) throws IOException {
        Set<String> seen=new HashSet<>();
        try (var in=Files.newBufferedReader(out.resolve(trait+"_scores.csv"));
             var csv=CSVFormat.DEFAULT.builder().setHeader().setSkipHeaderRecord(true).get().parse(in)) {
            assertEquals(List.of("s","sum_weights","N_variants"),csv.getHeaderNames());
            for (var row:csv) {
                assertEquals(3,row.size());
                int i=IDS.indexOf(row.get("s"));
                assertTrue(i>=0);
                assertTrue(seen.add(row.get("s")));
                assertEquals(sums[i],Double.parseDouble(row.get("sum_weights")),1e-12);
                assertEquals(counts[i],Integer.parseInt(row.get("N_variants")));
            }
        }
        assertEquals(Set.copyOf(IDS),seen);
    }

    @ParameterizedTest
    @ValueSource(strings={"mt","vds-gt","vds-local"})
    void referenceAndAlternateDosagesUseTheSelectedMissingCallPolicy(String mode) throws IOException {
        Path output=single(vcf(HEADER+FIRST+SECOND,false),mode,ALT+REF,0);
        boolean dense=mode.equals("mt");
        check(output,"asthma",new double[]{-1,2,5,dense ? 0 : -1},2,2,2,dense ? 0 : 2);
    }

    @ParameterizedTest
    @ValueSource(strings={"mt","vds-gt","vds-local"})
    void exactProjectedAlleleCountsDifferFromGenotypeCategories(String mode) throws IOException {
        String locus="chr1\t101\trs101\tA\tC,G\t.\tPASS\t.\tGT\t1/2\t2|2\t0/2\t1|0\n";
        Path output=single(vcf(HEADER+locus,true),mode,ALT,0);
        // GT 1/2 is heterozygous. GT 2/2 is hom-var even when the effect allele is ALT1.
        double[] expected=mode.equals("vds-local") ? new double[]{2.5,0,0,2.5} : new double[]{2.5,5,2.5,2.5};
        check(output,"asthma",expected,1,1,1,1);
    }

    @ParameterizedTest
    @ValueSource(strings={"LGT:LA","LA:LGT"})
    void localMapProjectsEachSampleOntoTheSameGlobalAlleles(String format) throws IOException {
        Path projected=vcf(HEADER+MULTI+"GT\t0/2\t2|2\t0/1\t./.\n",false);
        String cells=format.equals("LGT:LA")
                ? "0/1:0,2\t1|1:0,2\t0/1:0,1\t./.:."
                : "0,2:0/1\t0,2:1|1\t0,1:0/1\t.:./.";
        Path local=vcf(LOCAL_HEADER+MULTI+format+"\t"+cells+"\n",true);
        // Local index 1 represents G in the first two samples and C in the third.
        // Scoring A separately also checks that the missing call contributes two reference copies.
        for (boolean reference:List.of(false,true)) {
            String weight="rs101,2.5,chr1,101,"+(reference ? "A,G" : "G,A")+"\n";
            double[] sums=reference ? new double[]{2.5,0,2.5,5} : new double[]{2.5,5,0,0};
            Path globalOut=single(projected,"vds-local",weight,0);
            Path localOut=single(local,"vds-local",weight,0);
            check(globalOut,"asthma",sums,1,1,1,1);
            check(localOut,"asthma",sums,1,1,1,1);
            assertEquals(Files.readAllLines(globalOut.resolve("asthma_scores.csv")),
                    Files.readAllLines(localOut.resolve("asthma_scores.csv")));
        }
    }

    @ParameterizedTest
    @ValueSource(strings={"0,3","1,2","0,2,2"})
    void invalidLocalAlleleMapsFailWithoutLeakingTheSample(String map) throws IOException {
        String cells="0/1:"+map+"\t1|1:0,2\t0/1:0,1\t./.:.\n";
        single(vcf(LOCAL_HEADER+MULTI+"LGT:LA\t"+cells,false),"vds-local",ALT,2);
    }

    @ParameterizedTest
    @ValueSource(strings={"mt","vds-gt","vds-local"})
    void strandOnlyMatchRecordsCoverageButAddsNothing(String mode) throws IOException {
        // G/T would match C/A only after complementing. Keep all genotypes called.
        String rows=(FIRST+SECOND).replace("./.","1/1");
        Path output=single(vcf(HEADER+rows,false),mode,"rs101,9,chr1,101,G,T\n"+REF,0);
        check(output,"asthma",new double[]{-1,-0.5,0,0},2,2,2,2);
        assertFalse(Files.readString(output.resolve("WARNINGS.md")).isBlank());
    }

    @Test void sixFilesCanReuseOneLocusWithIndependentWeights() throws IOException {
        Path folder=Files.createDirectory(dir.resolve("weights"));
        for (int j=0;j<TRAITS.size();j++) {
            Path file=folder.resolve(TRAITS.get(j)+"_weights.csv");
            Files.writeString(file,WEIGHTS+"rs101,"+(j+1)+",chr1,101,C,A\n");
        }
        Path out=run(vcf(HEADER+FIRST,true),"mt",0,"--weights-dir",folder.toString());
        for (int j=0;j<TRAITS.size();j++) {
            double w=j+1;
            check(out,TRAITS.get(j),new double[]{0,w,2*w,0},1,1,1,0);
        }
    }

    @Test void lastTraitWithoutOverlapWithholdsAllPreviousScores() throws IOException {
        Path folder=Files.createDirectory(dir.resolve("weights"));
        for (String trait:TRAITS) {
            String weight=trait.equals("prostate_cancer") ? REF : ALT;
            Files.writeString(folder.resolve(trait+"_weights.csv"),WEIGHTS+weight);
        }
        // Only the last trait requires position 102. A failure must leave no CSV or coverage TSV.
        run(vcf(HEADER+FIRST,false),"mt",2,"--weights-dir",folder.toString());
    }

    @Test void duplicatePositionsWithinOneTraitFailEvenWithDifferentIds() throws IOException {
        single(vcf(HEADER+FIRST,false),"mt",ALT+"other,1,chr1,101,A,C\n",2);
    }

    @ParameterizedTest
    @ValueSource(strings={"1/.","./0","0/2"})
    void invalidCallsAfterValidRecordsNeverPublishPartialResults(String genotype) throws IOException {
        String rows=FIRST+SECOND.replace("0/0",genotype);
        single(vcf(HEADER+rows,false),"vds-local",ALT+REF,2);
    }

    @Test void duplicatedSampleIsRejectedWithoutPrintingItsId() throws IOException {
        String header=HEADER.replace("\t003\t","\t"+PRIVATE_ID+"\t");
        single(vcf(header+FIRST,false),"mt",ALT,2);
    }

    @ParameterizedTest
    @ValueSource(strings={"NaN","Infinity","-Infinity"})
    void nonfiniteWeightsAreRejected(String value) throws IOException {
        single(vcf(HEADER+FIRST,false),"mt",ALT.replace("2.5",value),2);
    }

    @Test void requireOneLocalRepresentation() throws IOException {
        String row=MULTI+"GT:LGT:LA\t0/0:1/1:0,2\t0/1:0/1:0,1\t0/1:0/1:0,1\t.:.:.\n";
        single(vcf(LOCAL_HEADER+row,false),"vds-local",ALT,2);
    }

    @ParameterizedTest
    @ValueSource(strings={"##reference=GRch37.p13","##reference=human_g1k_v37.fasta",
            "##contig=<ID=chr1,length=249250621>","##contig=<ID=chr1,assembly=HG19>"})
    void conflictingBuildInMetadata(String declaration) throws IOException {
        single(vcf(declaration+"\n"+HEADER+FIRST,false),"mt",ALT,2);
    }

    @Test void malformedAllelesFailBeforeScoring() throws IOException {
        single(vcf(HEADER+FIRST.replace("\tC\t","\tC \t"),false),"mt",ALT,2);
    }

    @Test void missingVcfAndMissingWeightsAreSkips() throws IOException {
        single(dir.resolve("absent.vcf"),"mt",ALT,3);
        Path input=vcf(HEADER+FIRST,false);
        run(input,"mt",3,"--weights",dir.resolve("absent.csv").toString(),"--trait","asthma");
        Path folder=Files.createDirectory(dir.resolve("incomplete"));
        for (String trait:TRAITS.subList(0,5))
            Files.writeString(folder.resolve(trait+"_weights.csv"),WEIGHTS+ALT);
        run(input,"mt",3,"--weights-dir",folder.toString());
    }
}
