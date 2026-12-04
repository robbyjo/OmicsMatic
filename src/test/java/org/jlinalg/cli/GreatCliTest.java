package org.jlinalg.cli;

import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class GreatCliTest {
    @TempDir Path tmp;

    @Test void explicitBackgroundCountsRegionsOnceAndChecksAllBedFields() throws Exception {
        Path sizes = input("sizes","chr1\t100\n");
        Path domains = input("domains","chr1\t0\t12\tgene1\t3\t+\nchr1\t1\t8\tgene2\t4\t-\n");
        Path background = input("all","chr1\t0\t4\ta\nchr1\t8\t12\tb\nchr1\t20\t21\tc\n");
        Path selected = input("selected","chr1\t0\t4\ta\n");
        Path sets = input("sets","term\tdescription\tgene1\tgene2\n");
        String[] args = {"enrich","--sizes",sizes.toString(),"--domains",domains.toString(),"--background",
                background.toString(),"--foreground",selected.toString(),"--gmt",sets.toString(),
                "--assembly","fixture","--out",tmp.resolve("result").toString()};
        assertEquals(0,GreatCli.run(args,System.out,System.err));
        String[] row = Files.readAllLines(tmp.resolve("result/enrichment.tsv")).get(1).split("\t");
        assertEquals(List.of("3","1","2","1"),List.of(row).subList(2,6));
        assertEquals(2.0/3,Double.parseDouble(row[10]),1e-14);
        Files.writeString(selected,"chr1\t0\t4\tdifferent_name\n");
        args[args.length-1] = tmp.resolve("invalid").toString();
        assertEquals(2,GreatCli.run(args,System.out,System.err));
        assertFalse(Files.exists(tmp.resolve("invalid")));
    }

    @Test void midpointBoundaryDuplicateTssAndStrandOrder() throws Exception {
        Path tss = input("sites","chr1\t20\t-\tb\nchr1\t20\t+\ta\nchr1\t31\t+\tc\n");
        var domains = GreatDomains.compute(tss,Map.of("chr1",50),"oneClosest",10,0,0);
        assertEquals(List.of(10,20,25),domains.stream().map(GreatDomains.Domain::start).toList());
        assertEquals(List.of(20,25,41),domains.stream().map(GreatDomains.Domain::end).toList());
        var region = new GreatDomains.Region("chr1",24,26,"peak","chr1\t24\t26");
        GreatDomains.associate(new ArrayList<>(List.of(region)),domains,(r,hits) -> {
            assertEquals(24,r.midpoint());
            assertEquals(List.of("b"), hits.stream().map(d -> d.tss().gene()).toList());
        });
    }

    @Test void retainsIdenticalRowsAsSeparateLociLikeOriginalGreat() throws Exception {
        Path tss = input("repeated","chr1\t20\t+\tsame\nchr1\t20\t+\tsame\n");
        var domains = GreatDomains.compute(tss,Map.of("chr1",45),"oneClosest",10,0,0);
        assertEquals(List.of(10,20),domains.stream().map(GreatDomains.Domain::start).toList());
        assertEquals(List.of(20,30),domains.stream().map(GreatDomains.Domain::end).toList());
    }

    private Path input(String name, String contents) throws Exception {
        return Files.writeString(tmp.resolve(name),contents);
    }
}
