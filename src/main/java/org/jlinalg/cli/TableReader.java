/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Use the reader's own parser and retain identifiers as text. Arguments are passed as data. */
final class TableReader {
    private TableReader() {}

    private static final String IMPORT="""
        args <- commandArgs(trailingOnly=TRUE)
        pkg <- args[[1]]
        if (!requireNamespace(pkg, quietly=TRUE)) quit(status=3)
        input <- args[[2]]
        skip <- as.integer(args[[3]])
        separator <- if (args[[4]]=="tab") "\\t" else ","
        options(warn=2)
        x <- switch(pkg,
            readxl=readxl::read_excel(input, sheet=if (length(args)>4) args[[5]] else 1,
                        skip=skip, na="NA", trim_ws=FALSE, col_types="text",
                        .name_repair="minimal", progress=FALSE),
            readr=readr::read_delim(input, delim=separator, skip=skip, col_types=readr::cols(.default="c"),
                        name_repair="minimal", na="NA", trim_ws=FALSE, progress=FALSE,
                        show_col_types=FALSE, num_threads=1),
            data.table=data.table::fread(file=input, sep=separator, skip=skip, header=TRUE,
                        na.strings="NA", colClasses="character", strip.white=FALSE,
                        check.names=FALSE, nThread=1L, showProgress=FALSE))
        if (pkg=="readr" && nrow(readr::problems(x))>0) stop("Malformed TSV records")
        if (is.null(x) || ncol(x)==0L || anyNA(names(x)) || any(!nzchar(names(x))) ||
            anyDuplicated(names(x))) stop("Check the selected header for blank or duplicate column names")
        for (col in x) if (any(col=="NA",na.rm=TRUE))
            stop("A literal NA string conflicts with the missing value token. Rename it in the source.")
        write.table(x,"import.tsv",row.names=FALSE,sep="\\t",quote=TRUE,na="NA",
                    qmethod="double",fileEncoding="UTF-8")
        writeLines(c(as.character(packageVersion(pkg)),R.version.string,
                     as.character(nrow(x)),as.character(ncol(x))),"reader.txt")
        """;

    static void run(Path input,Path dir,Map<String,String> opts,Map<String,Object> meta,
                    List<String> warnings) throws Exception {
        String reader=FollowupSupport.required(opts,"reader");
        if (!Set.of("readxl","readr","data.table").contains(reader))
            throw new IOException("Choose --reader readxl, readr or data.table");
        String delimiter=opts.getOrDefault("delimiter","tab");
        if (!Set.of("tab","comma").contains(delimiter) || (reader.equals("readxl") && opts.containsKey("delimiter")))
            throw new IOException("Use --delimiter tab or comma only with readr or data.table");
        if (!reader.equals("readxl")) meta.put("delimiter",delimiter);
        String sheet=opts.get("sheet");
        if (sheet!=null && (!reader.equals("readxl") || sheet.isBlank()))
            throw new IOException("--sheet requires readxl and a worksheet name");
        int skip=FollowupSupport.integer(opts,"skip",0,0,Integer.MAX_VALUE);
        int timeout=FollowupSupport.integer(opts,"timeout",300,1,86400);
        String exe=FollowupSupport.executable(opts.getOrDefault("rscript","Rscript"));
        Path script=Files.writeString(dir.resolve("reader.R"),IMPORT);
        Path log=dir.resolve("reader.log");
        var command=new ArrayList<>(List.of(exe,"--vanilla",script.toAbsolutePath().toString(),
                reader,input.toString(),Integer.toString(skip),delimiter));
        if (sheet!=null) command.add(sheet);
        int code=process(command,log,dir,timeout);
        if (code==3) throw new VariantScoreAnalysis.Unavailable("Install the R package "+reader
                +" in the library used by --rscript, or leave this import skipped");
        if (code!=0) throw new IOException("R reader failed. Check the sheet, header and file format. "+diagnostic(log));
        var version=Files.readAllLines(dir.resolve("reader.txt"));
        if (version.size()!=4) throw new IOException("The R reader did not report its version and dimensions");
        Path tsv=dir.resolve("import.tsv");
        var data=TableFrame.read(tsv);
        if (data.rows().size()!=Integer.parseInt(version.get(2)) || data.names().size()!=Integer.parseInt(version.get(3)))
            throw new IOException("The text conversion changed table dimensions");
        meta.put("reader",reader);
        meta.put("reader_version",version.get(0));
        meta.put("r_version",version.get(1));
        meta.put("skip",skip);
        if (sheet!=null) meta.put("sheet",sheet);
        meta.put("output_rows",data.rows().size());
        meta.put("output_columns",data.names().size());
        if (reader.equals("readxl")) warnings.add("Excel cells were read as text. Check empty cells, dates and formatted numbers.");
        String messages=diagnostic(log);
        if (!messages.isEmpty()) warnings.add("R reader diagnostics. "+messages);
        TableFrame.write(dir,data.names(),data.rows());
        for (Path p:List.of(script,log,tsv,dir.resolve("reader.txt"))) Files.delete(p);
    }
}
