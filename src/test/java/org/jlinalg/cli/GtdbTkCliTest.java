/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class GtdbTkCliTest {
    @TempDir Path dir;
    @Test void familyHelpExposesBothStockWorkflowsAndSummaries() {
        var capture=new ByteArrayOutputStream();
        assertEquals(0,GtdbTkCli.run(new String[]{"--help"},new PrintStream(capture),System.err));
        for(String op:List.of("classify-original","denovo-original","summarize")) assertTrue(capture.toString().contains(op));
        assertEquals(2,GtdbTkCli.run(new String[]{"unknown"},System.out,System.err));
    }
    @Test void historicalReleasesAreDistinctFromExecutables() {
        assertEquals("r95",GtdbTkCli.release("1.3.0",null)); assertEquals("r202",GtdbTkCli.release("1.6.0",null));
        assertEquals("r214",GtdbTkCli.release("2.3.2",null)); assertEquals("r220",GtdbTkCli.release("2.4.0",null));
        assertThrows(IllegalArgumentException.class,()->GtdbTkCli.release("1.4.2","r95"));
        assertThrows(IllegalArgumentException.class,()->GtdbTkCli.release("2.3.2","r220"));
    }
    @Test void aniOptionsUseTheSourceMutuallyExclusiveChoice() throws Exception {
        assertEquals(List.of("--skip_ani_screen"),GtdbTkCli.scientificOptions(true,"2.4.0",Map.of("skip-ani-screen","true"),dir));
        assertEquals(List.of("--mash_db",dir.resolve("reference.msh").toString()),GtdbTkCli.scientificOptions(true,"2.3.2",Map.of("build-mash-db","true"),dir));
        assertThrows(IllegalArgumentException.class,()->GtdbTkCli.scientificOptions(true,"2.4.0",Map.of(),dir));
        assertThrows(IllegalArgumentException.class,()->GtdbTkCli.scientificOptions(true,"1.6.0",Map.of("skip-ani-screen","true"),dir));
    }
    @Test void deNovoOptionsRetainScientificSourceSpelling() throws Exception {
        var opts=Map.of("domain","archaea","outgroup","p__T","taxa-filter","p__T,p__O","skip-reference-genomes","true");
        assertEquals(List.of("--archaea","--outgroup_taxon","p__T","--taxa_filter","p__T,p__O","--skip_gtdb_refs"),GtdbTkCli.scientificOptions(false,"2.3.2",opts,dir));
    }
    @Test void emptyInputIsAnActionableSkipAndInvalidFastaFails() throws Exception {
        int code=GtdbTkCli.run(new String[]{"classify-original","--genomes",dir.toString(),"--runtime-version","1.3.0","--out",dir.resolve("out").toString()},System.out,System.err);
        assertEquals(3,code); assertTrue(Files.readString(dir.resolve("out/WARNINGS.md")).contains("--extension"));
        Files.writeString(dir.resolve("one.fna"),"bad\n");
        assertThrows(java.io.IOException.class,()->GtdbTkResults.genomes(dir,"fna"));
    }
    @Test void missingStockMembersAndAReferenceOnlyTreeFail() throws Exception {
        assertThrows(java.io.IOException.class,()->GtdbTkResults.publish(true,"2.4.0",null,dir,dir,Set.of("a"),new LinkedHashMap<>(),new ArrayList<>()));
        Files.createDirectory(dir.resolve("infer"));
        Files.writeString(dir.resolve("infer/gtdbtk.ar53.decorated.tree"),"(ref1:1,ref2:2);");
        assertThrows(java.io.IOException.class,()->GtdbTkResults.publish(false,"2.3.2","archaea",dir,dir,Set.of("a"),new LinkedHashMap<>(),new ArrayList<>()));
    }
    @Test void decoratedTreeRetainsUserTipsAndExplicitlyFlagsAbsentGenomes() throws Exception {
        Path raw=Files.createDirectory(dir.resolve("raw"));Files.createDirectory(raw.resolve("infer"));
        Files.writeString(raw.resolve("infer/gtdbtk.ar53.decorated.tree"),"(ref:1,a:2);");
        var manifest=new LinkedHashMap<String,Object>();var warnings=new ArrayList<String>();
        GtdbTkResults.publish(false,"2.3.2","archaea",raw,dir,Set.of("a","b"),manifest,warnings);
        assertEquals(1,manifest.get("reported_genomes"));assertFalse(warnings.isEmpty());
        assertTrue(Files.readString(dir.resolve("genome-status.tsv")).contains("b\toutside_reported_domain_or_filtered"));
    }
}
