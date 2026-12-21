/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;

import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Export only the pinned European GRanges data, without installing the package. */
final class RapidoArchive {
    private RapidoArchive() {}

    static final String HG19 = "b9ce900472093a9cde10a86b0e2e8b84d1d05f66ba32b45c48e6325ebfc84582";
    static final String HG38 = "c03b930ab55473f1b5f11944ded12e80301080a421593c4afad70f08fa05ac9d";

    private static final Map<String,String> VERSIONS = Map.of(
            "2839c5c24140056b0008f6ab1850cd8c3d23a8a8478073e323f30981d22e7a4a", "2.3.0",
            "d630697e2fd17a88993524c8671a06ac7b907596a0c32dc18b2658637fd26605", "2.3.2");

    private record Reference(String suffix, int bytes, String dataHash, int rows, String tableHash) {}

    private static final String SCRIPT = """
            a <- commandArgs(trailingOnly=TRUE)
            d <- get(load(paste0("EUR_ld.blocks", a[1], ".rda")))
            s <- attr(d, "seqnames")
            r <- attr(d, "ranges")
            start <- attr(r, "start")
            y <- data.frame(CHR=rep(as.character(attr(s,"values")),attr(s,"lengths")),
                            START=start, END=start+attr(r,"width")-1L)
            write.table(y, "blocks.tsv", quote=FALSE, row.names=FALSE, sep="\\t")
            writeLines(as.character(getRversion()), "runtime.txt")
            """;

    static void run(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                    List<String> warnings) throws Exception {
        String build = FollowupSupport.required(opts, "build");
        Reference ref = switch (build) {
            case "hg19" -> new Reference("19", 16015,
                    "c0f271fbb56aea07186f4a02cce68ad6bbedcc554457e901656770f6ceda6079", 1703, HG19);
            case "hg38" -> new Reference("38", 6537,
                    "6e5d694e70165fb612aa600a3c7156c95a69515403de01865f6b843adf643c5c", 1336, HG38);
            default -> throw new IOException("Use --build hg19 or hg38 for the RapidoPGS European reference");
        };
        int timeout = FollowupSupport.integer(opts,"timeout",300,1,Integer.MAX_VALUE);
        String rscript = opts.containsKey("rscript")
                ? FollowupSupport.executable(FollowupSupport.required(opts,"rscript")) : "Rscript";
        Pin archive = input(opts,"archive");
        String version = VERSIONS.get(archive.sha256());
        if (version == null)
            throw new IOException("Archive SHA-256 mismatch. Supply the unmodified RapidoPGS 2.3.0 or 2.3.2 CRAN source tar.gz");
        String name = "EUR_ld.blocks"+ref.suffix()+".rda";
        String member = "RapidoPGS/data/"+name;
        manifest.put("archive_sha256",archive.sha256());
        manifest.put("rapidopgs_version",version);
        manifest.put("build",build);
        manifest.put("archive_member",member);
        Path work = Files.createTempDirectory(dir,"rapido-blocks-");
        try {
            Path data = work.resolve(name);
            CbioportalArchive.extract(archive.path(),member,ref.bytes(),archive.initial().size(),data);
            archive.check();
            if (!ref.dataHash().equals(FollowupSupport.hash(data)))
                throw new IOException("Invalid SHA-256 for "+member+". Restore the pinned archive before running R");
            manifest.put("rda_sha256",ref.dataHash());
            Path script = Files.writeString(work.resolve("extract.R"),SCRIPT);
            manifest.put("adapter_script_sha256",FollowupSupport.hash(script));
            manifest.put("rscript",rscript);
            Path log = work.resolve("R.log");
            int status = process(List.of(rscript,"--vanilla","extract.R",ref.suffix()),log,work,timeout);
            String message = diagnostic(log);
            if (status != 0)
                throw new IOException("RapidoPGS block extraction exited "+status+". Check --rscript and the R runtime. "+message);
            if (!message.isEmpty()) warnings.add("Review the R block extraction diagnostics. "+message);
            Path table = work.resolve("blocks.tsv"), runtime = work.resolve("runtime.txt");
            if (!Files.isRegularFile(runtime) || !Files.isRegularFile(table))
                throw new IOException("Missing R export or version. Supply an Rscript executable via --rscript");
            String rVersion = Files.readString(runtime).strip();
            if (rVersion.isEmpty()) throw new IOException("Missing R version for the exported blocks");
            String text = Files.readString(table).replace("\r\n","\n");
            Files.writeString(table,text);
            if (text.lines().count()!=ref.rows()+1 || !ref.tableHash().equals(FollowupSupport.hash(table)))
                throw new IOException("Block count or SHA-256 mismatch. Verify the Rscript installation and "+build+" archive");
            archive.check();
            if (build.equals("hg38"))
                warnings.add("WARNING. RapidoPGS hg38 contains 1,336 point-only records (START equals END). "
                        +"Only exact positions match. Check coverage before scoring and do not expand these points into intervals.");
            manifest.put("r_version",rVersion);
            manifest.put("block_rows",ref.rows());
            manifest.put("blocks_sha256",ref.tableHash());
            Files.move(table,dir.resolve("blocks.tsv"));
        } finally {
            FollowupSupport.removeTree(work);
        }
    }
}
