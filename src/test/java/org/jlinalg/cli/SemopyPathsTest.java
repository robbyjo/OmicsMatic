/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.apache.commons.csv.CSVFormat;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import static org.junit.jupiter.api.Assertions.*;

class SemopyPathsTest {
    @TempDir Path temp;
    private record Result(int code,Path dir,String log) {
        List<Map<String,String>> rows(String file) throws IOException {
            assertEquals(0,code,log);
            try(var reader=Files.newBufferedReader(dir.resolve(file+".tsv"));
                var parser=CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true).get().parse(reader)) {
                return parser.stream().map(r->r.toMap()).toList();
            }
        }
        double effect(String source,String target,String type,String route,String field) throws IOException {
            var row=rows("effects").stream().filter(x->x.get("source").equals(source) && x.get("target").equals(target)
                       && x.get("effect").equals(type) && x.get("path").equals(route)).findFirst().orElseThrow();
            return Double.parseDouble(row.get(field));
        }
    }

    private Result run(String data,String syntax,String... extras) throws IOException {
        Path model=Files.createTempFile(temp,"model",".txt"),input=Files.createTempFile(temp,"data",".tsv.gz");
        Files.writeString(model,syntax);
        try(var gz=new GZIPOutputStream(Files.newOutputStream(input))){gz.write(data.getBytes(StandardCharsets.UTF_8));}
        Path output=temp.resolve(UUID.randomUUID().toString());
        var args=new ArrayList<>(List.of("--data",input.toString(),"--model",model.toString(),"--out",output.toString()));
        args.addAll(List.of(extras));var log=new ByteArrayOutputStream();
        try(var stream=new PrintStream(log)) {
            int code=SemopyPaths.run(args.toArray(String[]::new),stream,stream);
            return new Result(code,output,log.toString(StandardCharsets.UTF_8));
        }
    }
    private static double sign(int index,int bit) {return (index & (1<<bit))==0 ? -1 : 1;}
    private static String panel() {
        var data=new StringBuilder("X\tM\tY\tZ\tunused\n");
        for(int i=0;i<16;i++) {
            double x=sign(i,0),z=sign(i,1),m=2*x+.5*z+sign(i,2),y=.5*x+3*m+.25*z+sign(i,3);
            data.append(x+"\t"+m+"\t"+y+"\t"+z+"\tNA\n");
        }
        return data.toString();
    }
    private static final String BASIC="Y ~ b*M + c*X + Z\nM ~ a*X + Z # reversed equation order\n";

    @Test void exactConditionalGaussianScalesAndProductInformation() throws Exception {
        Result r=run(panel(),BASIC,"--via","X>M>Y");
        assertEquals(.5,r.effect("X","Y","direct","","estimate"),1e-12);
        assertEquals(6,r.effect("X","Y","indirect","","estimate"),1e-12);
        assertEquals(6.5,r.effect("X","Y","total","","estimate"),1e-12);
        assertEquals(6,r.effect("X","Y","path","X>M>Y","estimate"),1e-12);
        assertEquals(Math.sqrt(13.0/16),r.effect("X","Y","path","X>M>Y","std_error"),1e-12);
        assertEquals(Math.sqrt(13.0/16),r.effect("X","Y","indirect","","std_error"),1e-12);
        assertEquals(0,Double.parseDouble(r.rows("fit").get(0).get("mlw_objective")),1e-12);
        assertEquals(5,r.rows("paths").size());
        for(var row:r.rows("residuals")) assertEquals(1,Double.parseDouble(row.get("variance")),1e-12);
        assertEquals(10,r.rows("implied-covariance").size());
    }

    @Test void distinctSerialRoutesCanHaveOppositeSigns() throws Exception {
        var data=new StringBuilder("X\tA\tB\tC\tY\n");
        for(int i=0;i<32;i++) {
            double x=sign(i,0),a=2*x+sign(i,1),b=-x+sign(i,2),c=.5*a+2*b+sign(i,3),y=x+3*c+sign(i,4);
            data.append(x+"\t"+a+"\t"+b+"\t"+c+"\t"+y+"\n");
        }
        Result r=run(data.toString(),"C ~ A + B\nA ~ X\nB ~ X\nY ~ X + C","--via","X>A>C>Y;X>B>C>Y");
        assertEquals(3,r.effect("X","Y","path","X>A>C>Y","estimate"),1e-12);
        assertEquals(-6,r.effect("X","Y","path","X>B>C>Y","estimate"),1e-12);
        assertEquals(-3,r.effect("X","Y","indirect","","estimate"),1e-12);
        assertEquals(-2,r.effect("X","Y","total","","estimate"),1e-12);
        assertEquals(0,r.effect("A","Y","direct","","std_error"),0);
    }

    @Test void missingOmissionIsExplicitAndUsesOnlyModeledColumns() throws Exception {
        String extra=panel()+"1\tNA\t1\t0\t99\n";
        assertEquals(2,run(extra,BASIC).code);
        Result r=run(extra,BASIC,"--missing","complete");
        assertEquals("16",r.rows("fit").get(0).get("observations"));
        assertEquals("M",r.rows("rows").get(16).get("missing_variables"));
        assertEquals(6,r.effect("X","Y","indirect","","estimate"),1e-12);
    }

    @Test void invalidModelCyclesAndDegenerateDataHaveNoScientificOutput() throws Exception {
        for(String model:List.of("M ~ X\nX ~ M","F =~ X + M","Y ~~ X","Y ~ M + M","Y ~ a*X + a*M",
                    "Y ~ 0.5*M","Y ~ 1 + M","Y ~ START*M","Y ~ missing")) {
            Result bad=run(panel(),model);
            assertEquals(2,bad.code,model);assertFalse(Files.exists(bad.dir.resolve("paths.tsv")));
        }
        assertEquals(2,run("X\tM\tY\n1\t2\t3\n2\t4\t0\n3\t6\t1\n4\t8\t2\n","M ~ X\nY ~ M").code);
        assertEquals(2,run(panel(),BASIC,"--via","Y>M>X").code);
        assertEquals(2,run(panel(),BASIC,"--via","X>M>Y;X>M>Y").code);
    }
}
