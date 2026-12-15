/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.JsonObject;
import com.google.gson.JsonParser;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MatplotlibArtistTableTest {
    @TempDir Path dir;
    private static final List<String> BASE=List.of("row","series","x_label","y_label","x","y",
            "lower","upper","end","base","artist","color");

    @Test void defaultsToFirstObservedCategoriesAndChecksInapplicableOptions() throws Exception {
        var opts=new HashMap<>(Map.of("kind","heatmap","x","col","y","row","value","val"));
        var req=MatplotlibOriginal.settings(opts);
        assertEquals("category",req.get("x-type"));
        assertEquals("viridis",req.get("cmap"));
        assertEquals(true,req.get("colorbar"));
        assertEquals(false,req.get("square"));
        for (var wrong:List.of(Map.of("series","group"),Map.of("colors","palette.tsv"),Map.of("x-type","numeric"),
                Map.of("vmin","Infinity"),Map.of("vmin","1","vmax","0"),Map.of("xmin","2","xmax","3"))) {
            var bad=new HashMap<>(opts); bad.putAll(wrong);
            assertThrows(Exception.class,()->MatplotlibOriginal.settings(bad));
        }
        var scatter=Map.of("kind","scatter","x","n","y","ve","label","text",
                "label-x","lx","label-y","ly","ymin","0","ymax","1.1");
        assertEquals(1.1,MatplotlibOriginal.settings(scatter).get("ymax"));
        for (String key:List.of("label","label-y","ymax")) {
            var bad=new HashMap<>(scatter); bad.remove(key);
            assertThrows(Exception.class,()->MatplotlibOriginal.settings(bad));
        }
    }

    @Test void heatmapAcceptsBomGzipAndChecksEachQuadMeshCellAgainstItsLabeledValue() throws Exception {
        Path input=dir.resolve("matrix.TSV.GZ");
        try (var zip=new GZIPOutputStream(Files.newOutputStream(input))) {
            zip.write("\ufeffcol\trow\tval\nB\tY\t-0.5\nA\tY\t1\n".getBytes(StandardCharsets.UTF_8));
        }
        var req=MatplotlibOriginal.settings(Map.of("kind","heatmap","x","col","y","row","value","val"));
        req.put("input",input.toString());
        var meta=JsonParser.parseString("""
                {"categories":{"x":["B","A"],"y":["Y"]},"xlim":[0,2],"ylim":[1,0],
                 "heatmap":{"cmap":"viridis","square":false,"colorbar":true,"vmin":-0.5,"vmax":1.0}}
                """).getAsJsonObject();
        String header=String.join("\t",BASE)+"\tvalue\n";
        String one="1\t\tB\tY\t0.5\t0.5\t\t\t\t\tQuadMesh\t#440154ff\t-0.5\n";
        String two="2\t\tA\tY\t1.5\t0.5\t\t\t\t\tQuadMesh\t#fde725ff\t1.0\n";
        write(meta,header+one+two);
        MatplotlibArtistTable.check(dir,req,meta,BASE,2);
        for (String invalid:List.of(two.replace("1.5","0.5"),two.replace("1.0","0.0"),
                two.replace("QuadMesh","PathCollection"),two.replace("#fde725ff","red"))) {
            write(meta,header+one+invalid);
            assertThrows(IOException.class,()->MatplotlibArtistTable.check(dir,req,meta,BASE,2));
        }
    }

    @Test void checksOptionalExplicitTextCoordinatesAndBlankLabels() throws Exception {
        Path input=Files.writeString(dir.resolve("scatter.tsv"),"n\tve\tt\tlx\tly\n1\t0.5\t A \t2\t0.7\n3\t0.2\t\t\t\n");
        var req=MatplotlibOriginal.settings(Map.of("kind","scatter","x","n","y","ve","label","t",
                "label-x","lx","label-y","ly","ymin","0","ymax","1.1"));
        req.put("input",input.toString());
        var meta=JsonParser.parseString("{\"categories\":{\"x\":[],\"y\":[]},\"xlim\":[0,4],\"ylim\":[0,1.1]}").getAsJsonObject();
        String data=String.join("\t",BASE)+"\tlabel\tlabel_x\tlabel_y\n"
                +"1\t\t\t\t1\t0.5\t\t\t\t\tPathCollection\t#440154ff\t A \t2\t0.7\n"
                +"2\t\t\t\t3\t0.2\t\t\t\t\tPathCollection\t#440154ff\t\t\t\n";
        write(meta,data);
        MatplotlibArtistTable.check(dir,req,meta,BASE,2);
        write(meta,data.replace("0.7","0.9"));
        assertThrows(IOException.class,()->MatplotlibArtistTable.check(dir,req,meta,BASE,2));
    }

    private void write(JsonObject meta,String data) throws IOException {
        Path f=Files.writeString(dir.resolve("artists.tsv"),data);
        meta.addProperty("artists_sha256",FollowupSupport.hash(f));
    }
}
