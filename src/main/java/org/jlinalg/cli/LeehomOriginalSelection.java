/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.SAMFileWriterFactory;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.ValidationStringency;
import htsjdk.samtools.fastq.FastqReader;
import java.io.BufferedWriter;
import java.io.OutputStreamWriter;
import java.nio.charset.StandardCharsets;
import java.util.zip.GZIPOutputStream;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.sql.Connection;
import java.sql.DriverManager;
import java.sql.PreparedStatement;
import java.sql.SQLException;
import java.util.List;
import java.util.Map;

/** Joins the source's consensus calls to post-key mate lengths, including reordered multi-threaded output. */
final class LeehomOriginalSelection {
    private LeehomOriginalSelection() {}

    static void filter(Map<String,Path> inputs, Path dir, LeehomKernel kernel,
                       LeehomProcess.Selection cut, boolean multi, List<String> warnings) throws IOException, SQLException {
        // The CLI fat JAR includes other JDBC drivers ahead of SQLite in its service descriptor.
        try { Class.forName("org.sqlite.JDBC"); }
        catch (ClassNotFoundException ex) { throw new IOException("The packaged SQLite driver is missing",ex); }
        Path index=dir.resolve(".study-input.sqlite");
        var tally=new LeehomProcess.Tally();
        long merged=0;
        try (Connection db=DriverManager.getConnection("jdbc:sqlite:"+index)) {
            try (var sql=db.createStatement()) {
                sql.execute("PRAGMA journal_mode=OFF");
                sql.execute("CREATE TABLE lengths (id TEXT PRIMARY KEY, a INTEGER, b INTEGER) WITHOUT ROWID");
            }
            db.setAutoCommit(false);
            // A repeated name is safe only if all raw records give the same physical lengths.
            String insert="INSERT INTO lengths VALUES (?,?,?) ON CONFLICT(id) DO UPDATE SET a=-1 "
                    +"WHERE lengths.a<>excluded.a OR lengths.b<>excluded.b";
            try (var raw=db.prepareStatement(insert)) {
                if (inputs.containsKey("bam")) indexBam(inputs.get("bam"),raw,kernel);
                else indexFastq(inputs,raw,kernel);
            }
            db.commit();
            try (var lookup=db.prepareStatement("SELECT a,b FROM lengths WHERE id=?")) {
                if (inputs.containsKey("bam")) {
                    try (var reader=bam().open(dir.resolve("reads.bam"));
                         var eligible=new SAMFileWriterFactory().makeBAMWriter(reader.getFileHeader(),true,dir.resolve("eligible-merged.bam"))) {
                        for (var record:reader) {
                            Integer flags=record.getIntegerAttribute("FF");
                            if (record.getReadPairedFlag() || flags==null || (flags&2)==0) continue;
                            var result=observed(lookup,record.getReadName(),record.getReadString());
                            if (result==null) continue; // A standalone input already had FF set.
                            merged++;
                            if (tally.admit(result,cut)) eligible.addAlignment(record);
                        }
                    }
                } else {
                    try (var reads=new FastqReader(dir.resolve("reads.fq.gz").toFile());
                         var eligible=new BufferedWriter(new OutputStreamWriter(new GZIPOutputStream(Files.newOutputStream(
                                 dir.resolve("eligible-merged.fq.gz"))),StandardCharsets.UTF_8))) {
                        for (var read:reads) {
                            // The historical multi driver writes the raw R1 header; serial writes the normalized pair name.
                            String id=multi?name(read.getReadName(),"/1"):read.getReadName();
                            var result=observed(lookup,id,read.getReadString());
                            if (result==null) throw new IOException("Unexpected standalone FASTQ call "+read.getReadName());
                            merged++;
                            if (tally.admit(result,cut)) {
                                String plus=read.getBaseQualityHeader()==null?"":read.getBaseQualityHeader();
                                eligible.write("@"+read.getReadName()+"\n"+read.getReadString()+"\n+"+plus+"\n"
                                        +read.getBaseQualityString()+"\n");
                            }
                        }
                    }
                }
            }
        } finally { Files.deleteIfExists(index); }
        tally.writeSelection(dir,cut,merged);
        if (tally.eligible==0) warnings.add("No merged read passed the selected overlap and length cutoffs.");
    }

    private static SamReaderFactory bam() {
        return SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT);
    }

    private static void indexFastq(Map<String,Path> inputs, PreparedStatement raw, LeehomKernel kernel)
            throws IOException, SQLException {
        try (var left=new FastqReader(inputs.get("r1").toFile()); var right=new FastqReader(inputs.get("r2").toFile())) {
            while (left.hasNext() && right.hasNext()) {
                var a=left.next(); var b=right.next();
                String id=name(a.getReadName(),"/1");
                if (!id.equals(name(b.getReadName(),"/2"))) throw new IOException("Unmatched FASTQ pair "+id);
                addPair(raw,kernel,id,a.getReadString(),b.getReadString());
            }
            if (left.hasNext() || right.hasNext()) throw new IOException("The two FASTQ files have different read counts");
        }
    }

    private static String name(String header,String suffix) {
        int end=header.indexOf(' ');
        String id=end<0?header:header.substring(0,end);
        return id.endsWith(suffix)?id.substring(0,id.length()-2):id;
    }

    private static void indexBam(Path input, PreparedStatement raw, LeehomKernel kernel) throws IOException, SQLException {
        try (var reader=bam().open(input); var it=reader.iterator()) {
            while (it.hasNext()) {
                var a=it.next();
                if (!a.getReadPairedFlag()) { add(raw,a.getReadName(),-2,-2); continue; }
                if (!it.hasNext()) throw new IOException("Missing BAM mate for "+a.getReadName());
                var b=it.next();
                if (!b.getReadPairedFlag() || !a.getReadName().equals(b.getReadName()) ||
                        a.getFirstOfPairFlag()==b.getFirstOfPairFlag() ||
                        a.getFirstOfPairFlag()==a.getSecondOfPairFlag() || b.getFirstOfPairFlag()==b.getSecondOfPairFlag())
                    throw new IOException("BAM requires matching adjacent first and second mates for "+a.getReadName());
                SAMRecord first=a.getFirstOfPairFlag()?a:b, second=a.getFirstOfPairFlag()?b:a;
                addPair(raw,kernel,a.getReadName(),first.getReadString(),second.getReadString());
            }
        }
    }

    private static void addPair(PreparedStatement raw,LeehomKernel kernel,String id,String a,String b) throws SQLException {
        int[] skip=kernel.keys(a,b);
        if (skip!=null) add(raw,id,a.length()-skip[0],b.length()-skip[1]);
    }

    private static void add(PreparedStatement raw,String id,int a,int b) throws SQLException {
        raw.setString(1,id); raw.setInt(2,a); raw.setInt(3,b); raw.executeUpdate();
    }

    private static LeehomKernel.Result observed(PreparedStatement lookup,String id,String consensus) throws IOException, SQLException {
        lookup.setString(1,id);
        try (var row=lookup.executeQuery()) {
            if (!row.next()) throw new IOException("Original merged read has no matching raw pair: "+id);
            int a=row.getInt(1), b=row.getInt(2), n=consensus.length();
            if (a==-2) return null;
            if (a<0) throw new IOException("Repeated raw read name has conflicting mate lengths: "+id);
            int overlap=(int)Math.max(0L,(long)Math.min(n,a)+Math.min(n,b)-n);
            return new LeehomKernel.Result(' ',consensus,"",overlap);
        }
    }
}
