/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.awt.image.BufferedImage;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import javax.imageio.ImageIO;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.cli.GlandRoiCli.*;

class GlandRoiCliTest {
    @TempDir Path dir;

    private List<Point> box(double left, double top, double right, double bottom) {
        return List.of(new Point(left,top),new Point(right,top),new Point(right,bottom),new Point(left,bottom));
    }
    private Ring include(String id, String gland, List<Point> points) {
        return new Ring(gland,"MUC6+",id,"include",points);
    }
    private Section section(Ring... rings) {
        return new Section(new Scale(0.5,3),List.of(rings));
    }

    @Test void calibratedUnionWithSubtractedHole() throws Exception {
        var glands=build(section(include("r1","g",box(0,0,10,10)),include("r2","g",box(4,0,15,10)),
                new Ring("g","MUC6+","r3","exclude",box(6,2,8,7))));
        assertEquals(1,glands.size());
        assertEquals((150-10)*1.5,glands.get(0).um2(),1e-10);
        assertFalse(strictlyInside(glands.get(0).shape(),7,3));
        assertTrue(strictlyInside(glands.get(0).shape(),9,3));
    }
    @Test void independentDisjointComponents() throws Exception {
        var shape=build(section(include("1","g",box(0,0,3,2)),include("2","g",box(9,0,12,2)))).get(0).shape();
        assertEquals(12,moments(shape).area(),1e-10);
        assertEquals(6,moments(shape).x(),1e-10);
    }
    @Test void touchingGlandsAllowed() throws Exception {
        assertEquals(2,build(section(include("1","A",box(0,0,3,2)),include("2","B",box(3,0,5,2)))).size());
    }
    @Test void overlappingGlandsRejected() {
        assertThrows(IOException.class,()->build(section(include("1","A",box(0,0,3,2)),include("2","B",box(2,0,5,2)))));
    }
    @Test void conflictingGroupsRejected() {
        assertThrows(IOException.class,()->build(section(include("1","A",box(0,0,3,2)),
                new Ring("A","control","2","include",box(10,1,14,3)))));
    }
    @Test void exclusionOutside() {
        assertThrows(IOException.class,()->build(section(include("1","A",box(0,0,3,2)),
                new Ring("A","MUC6+","2","exclude",box(1,1,4,2)))));
    }
    @Test void emptyGland() {
        assertThrows(IOException.class,()->build(section(include("1","A",box(0,0,3,2)),
                new Ring("A","MUC6+","2","exclude",box(0,0,3,2)))));
    }
    @Test void boundaryPolicies() throws Exception {
        var shape=polygon("A",box(2,2,4,7));
        assertFalse(strictlyInside(shape,2,3));
        assertFalse(strictlyInside(shape,4,3));
        assertFalse(strictlyInside(shape,2,2));
        assertTrue(strictlyInside(shape,2.01,2.01));
    }
    @Test void triangleReversedFarFromOrigin() throws Exception {
        double d=1_000_000;
        var m=moments(polygon("x",List.of(new Point(d,d),new Point(d,d+0.5),new Point(d+0.25,d))));
        assertEquals(0.0625,m.area(),1e-12);
        assertEquals(d+0.25/3,m.x(),1e-10);
        assertEquals(d+0.5/3,m.y(),1e-10);
    }
    @Test void rejectsRepeatedPoint() {
        assertThrows(IOException.class,()->polygon("A",List.of(new Point(0,0),new Point(1,1),new Point(0,0))));
    }
    @Test void rejectsSelfIntersection() {
        assertThrows(IOException.class,()->polygon("A",List.of(new Point(0,0),new Point(1,1),new Point(0,1),new Point(1,0))));
    }
    @Test void rejectsCollinear() {
        assertThrows(IOException.class,()->polygon("A",List.of(new Point(0,0),new Point(1,1),new Point(2,2))));
    }

    private Path image() throws Exception {
        var file=dir.resolve("section.png");
        ImageIO.write(new BufferedImage(12,8,BufferedImage.TYPE_INT_RGB),"png",file.toFile());
        return file;
    }
    private Path invoke(int code,String op, Path file,String... extras) throws Exception {
        var out=dir.resolve("out");
        var args=new ArrayList<>(List.of(op,"--input",file.toString(),"--out",out.toString()));
        args.addAll(List.of(extras));
        var bytes=new ByteArrayOutputStream();
        try (var stream=new PrintStream(bytes)) {
            int actual=run(args.toArray(String[]::new),stream,stream);
            assertEquals(code,actual,bytes.toString());
        }
        if (code!=0) {
            String label=code==2?"FAIL2":"SKIP3";
            assertTrue(bytes.toString().contains(label));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(label));
            for (String s:List.of("annotate.html","section.png","membership.tsv","glands.tsv","groups.tsv","outlines.tsv"))
                assertFalse(Files.exists(out.resolve(s)));
        }
        return out;
    }
    private Path outlines(Path source) throws Exception {
        StringBuilder rows = new StringBuilder("image_sha256\tum_x\tum_y\tgland\tgroup\tring\trole\tvertex\tx\ty\n");
        int i=0;
        for (var p:box(0,0,10,8)) rows.append(FollowupSupport.hash(source)).append("\t1\t2\tA\tMUC6+\t1\tinclude\t")
                .append(++i).append('\t').append(p.x()).append('\t').append(p.y()).append('\n');
        return Files.writeString(dir.resolve("roi.tsv"),rows);
    }
    @Test void editorUsesOriginalBindingAndSeparatePreview() throws Exception {
        Path source=image();
        Path out=invoke(0,"outline",source,"--spacing-um","0.25,0.4");
        String html=Files.readString(out.resolve("annotate.html"));
        assertTrue(html.contains(FollowupSupport.hash(source)));
        assertTrue(html.contains("section.png"));
        assertTrue(html.contains("umX=0.25,umY=0.4"));
        assertFalse(html.contains("<script src"));
        assertFalse(html.contains("$HEADER"));
    }
    @Test void missingImage() throws Exception {
        invoke(3,"outline",dir.resolve("missing"),"--spacing-um","1,1");
    }
    @Test void invalidImage() throws Exception {
        invoke(2,"outline",Files.writeString(dir.resolve("bad"),"bad"),"--spacing-um","1,1");
    }
    @ParameterizedTest @ValueSource(strings={"0,1","-1,1","1,2,3","1,NaN","Infinity,1"})
    void invalidSpacing(String value) throws Exception {
        invoke(2,"outline",image(),"--spacing-um",value);
    }
    @Test void inconsistentCalibration() throws Exception {
        Path src=image(), roi=outlines(src);
        Files.writeString(roi,Files.readString(roi).replaceFirst("\t1\t2\tA","\t1\t4\tA"));
        invoke(2,"outline",src,"--outlines",roi.toString());
    }
    @Test void untrustedIdentifier() throws Exception {
        Path src=image(), roi=outlines(src);
        Files.writeString(roi,Files.readString(roi).replace("\tA\t","\t</script>\t"));
        invoke(2,"outline",src,"--outlines",roi.toString());
    }
    @Test void vertexOutsideImage() throws Exception {
        Path src=image(), roi=outlines(src);
        Files.writeString(roi,Files.readString(roi).replace("\t10.0\t","\t13.0\t"));
        invoke(2,"outline",src,"--outlines",roi.toString());
    }
    @Test void nonconsecutiveVertex() throws Exception {
        Path src=image(), roi=outlines(src);
        Files.writeString(roi,Files.readString(roi).replace("include\t1","include\t2"));
        invoke(2,"outline",src,"--outlines",roi.toString());
    }
    @Test void calibrationOverrideRejected() throws Exception {
        Path src=image();
        invoke(2,"outline",src,"--outlines",outlines(src).toString(),"--spacing-um","1,2");
    }

    private Path count(int expected,String markerRows,String vertices) throws Exception {
        Path src=image();
        Path m=Files.writeString(dir.resolve("m.tsv"),"cell\tdiameter_um\tcd3\tcd4\tcd8\ttcrd\n"+markerRows);
        Path v=Files.writeString(dir.resolve("v.tsv"),"cell\tvertex\tx\ty\n"+vertices);
        return invoke(expected,"count",src,"--outlines",outlines(src).toString(),"--cells",m.toString(),"--vertices",v.toString());
    }
    static final String ROW="a\t5\t26\t21\t11\t10\n";
    static final String CELL="a\t1\t1\t1\na\t2\t7\t1\na\t3\t1\t7\n";
    @Test void emptyDetectionsStillProvideZeroCounts() throws Exception {
        assertTrue(Files.readString(count(0,"","").resolve("glands.tsv")).contains("CD3+\t0\t0.0"));
    }
    @Test void countAndCalibration() throws Exception {
        Path dir=count(0,ROW,CELL);
        assertTrue(Files.readString(dir.resolve("groups.tsv")).contains("160.0\tCD3+CD4+CD8+TCRd-\t1\t6250.0"));
    }
    @Test void missingMeasurement() throws Exception { count(2,"",CELL); }
    @Test void missingVertices() throws Exception { count(2,ROW,""); }
    @Test void duplicateMeasurements() throws Exception { count(2,ROW+ROW,CELL); }
    @Test void invalidMeasurement() throws Exception { count(2,ROW.replace("26","NaN"),CELL); }
}
