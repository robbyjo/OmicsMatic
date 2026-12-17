/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** P250 MILTON file conversions and cohort projection through local PyArrow. */
final class PyArrowCli {
    private PyArrowCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || args[0].equals("--help")) {
            out.println("""
                    pyarrow ehr --input gp_clinical.txt [--block-bytes N] --python EXE --out NEW
                    pyarrow ukb --input cohort.csv --schema fields.tsv --python EXE --out NEW
                    pyarrow project --input PARQUET --columns field1,field2 [--exclude eids.txt] --python EXE --out NEW
                      ehr streams the five MILTON clinical columns from a CP1252 TSV into Parquet parts.
                      ukb converts a CP1252 CSV partition. Schema needs field_id and value_type.
                      project reads a local Parquet file or parts directory. eid is always included.
                      Use a trusted PyArrow 14.0.2 environment and trusted local inputs.
                      SKIP3 missing runtime or file. FAIL2 invalid data. See docs/literature/pyarrow.md.""");
            return 0;
        }
        try {
            String mode=args[0];
            var keys=new HashSet<>(Set.of("python","input","timeout","out"));
            switch (mode) {
                case "ukb" -> keys.add("schema");
                case "ehr" -> keys.add("block-bytes");
                case "project" -> keys.addAll(Set.of("columns","exclude"));
                default -> throw new IOException("Choose ehr, ukb or project");
            }
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),keys);
            return VariantScoreAnalysis.execute("pyarrow",mode,opts,out,err,(d,m,w)->run(mode,opts,d,m,w));
        } catch (Exception ex) {
            err.println("FAIL2. "+ex.getMessage()+". Check pyarrow --help.");
            return 2;
        }
    }

    private static List<Path> parts(Path file) throws IOException {
        if (!Files.isDirectory(file)) return List.of(file);
        try (var stream=Files.list(file)) {
            var list=stream.filter(p->p.getFileName().toString().endsWith(".parquet"))
                    .sorted().toList();
            if (list.isEmpty()) throw new VariantScoreAnalysis.Unavailable("Supply a directory containing .parquet files");
            for (Path f:list) if (!Files.isRegularFile(f,LinkOption.NOFOLLOW_LINKS))
                throw new IOException("Use regular Parquet files without links or subpartitions");
            return list;
        }
    }

    private static void run(String mode,Map<String,String> opt,Path dir,Map<String,Object> m,List<String> warnings)
            throws Exception {
        int timeout=positive(opt.getOrDefault("timeout","3600"),"timeout");
        int block=positive(opt.getOrDefault("block-bytes","1073741824"),"block-bytes");
        Path source=Path.of(FollowupSupport.required(opt,"input")).toAbsolutePath().normalize();
        boolean project=mode.equals("project");
        if (Files.isDirectory(source) && !project) throw new IOException("Use a text file for conversion");
        if (Files.isDirectory(source) && dir.toAbsolutePath().normalize().startsWith(source))
            throw new IOException("Choose an output outside the source dataset");
        var files=parts(source);
        var pins=new ArrayList<Pin>();
        var hashes=new LinkedHashMap<String,String>();
        for (var path:files) {
            Pin pin=Pin.read(path);
            pins.add(pin);
            hashes.put(path.getFileName().toString(),pin.sha256());
        }
        m.put("sources_sha256",hashes);
        var task=new LinkedHashMap<String,Object>();
        task.put("mode",mode);
        task.put("files",files.stream().map(Path::toString).toList());
        task.put("block",block);
        if (project) {
            var cols=List.of(FollowupSupport.required(opt,"columns").split(",",-1));
            if (cols.stream().anyMatch(c->c.isBlank() || !c.equals(c.strip()) || c.equals("eid"))
                    || new HashSet<>(cols).size()!=cols.size())
                throw new IOException("Give unique comma-separated field names excluding eid");
            task.put("columns",cols);
        }
        if (mode.equals("ukb") || opt.containsKey("exclude")) {
            String key=project?"exclude":"schema";
            var aux=input(opt,key);
            pins.add(aux);
            m.put(key+"_sha256",aux.sha256());
            task.put(key,aux.path().toString());
        }
        if (!opt.containsKey("python") || !Files.isRegularFile(Path.of(opt.get("python"))))
            throw new VariantScoreAnalysis.Unavailable("Set --python to an interpreter with docs/literature/pyarrow/requirements.txt installed");
        var python=Path.of(opt.get("python")).toAbsolutePath().normalize();
        var script=Files.writeString(dir.resolve("convert.py"),SCRIPT);
        var json=Files.writeString(dir.resolve("task.json"),new com.google.gson.Gson().toJson(task));
        var log=dir.resolve("runtime.log");
        m.put("adapter_sha256",FollowupSupport.hash(script));
        int exit=process(List.of(python.toString(),"-I","-B","-X","utf8","convert.py"),log,dir,timeout);
        if (exit==3) throw new VariantScoreAnalysis.Unavailable("Install the pinned PyArrow requirements. "+diagnostic(log));
        if (exit!=0) throw new IOException("PyArrow failed. "+diagnostic(log));
        for (Pin pin:pins) pin.check();
        if (!files.equals(parts(source))) throw new IOException("Input file set changed");
        if (mode.equals("ehr") && Files.readString(log).contains("event_dt was not inferred"))
            warnings.add("event_dt was not inferred as a timestamp. Inspect missing or malformed dates and supply day/month/year values in the first block before date analysis.");
        Files.delete(script);
        Files.delete(json);
        var summary=dir.resolve("summary.tsv");
        if (!Files.isRegularFile(summary)) throw new IOException("Runtime produced no summary. Check --python");
        try (var r=open(summary,"python","pyarrow","pandas","numpy","input_rows","output_rows","parts","omitted")) {
            var rows=r.getRecords();
            if (rows.size()!=1 || !"14.0.2".equals(field(rows.get(0),"pyarrow"))) throw new IOException("Unexpected runtime summary");
            var row=rows.get(0);
            int n=positive(field(row,"parts"),"parts");
            if (project) {
                if (!Files.isRegularFile(dir.resolve("cohort.tsv"))) throw new IOException("Missing projection");
            } else {
                for (int i=0;i<n;i++) if (!Files.isRegularFile(dir.resolve("part-"+i+".parquet")))
                    throw new IOException("Missing Parquet part "+i);
            }
            m.put("runtime_summary",row.toMap());
            if (!field(row,"omitted").equals("0"))
                warnings.add("MILTON omitted "+field(row,"omitted")+" columns. Review omitted.tsv and supply missing field types if needed.");
            if (field(row,"output_rows").equals("0")) warnings.add("No output records. Check exclusions and source rows.");
        }
    }

    private static final String SCRIPT="""
            import csv, json, platform, re, sys, warnings
            from pathlib import Path
            try:
                import pyarrow as pa
                import pyarrow.csv as pc
                import pyarrow.parquet as pq
                import pandas as pd
                import numpy as np
            except Exception:
                print("PyArrow, pandas or NumPy could not be imported.")
                sys.exit(3)
            versions = [platform.python_version(), pa.__version__, pd.__version__, np.__version__]
            if versions[1:] != ['14.0.2','2.1.4','1.22.4']:
                print("Expected PyArrow 14.0.2, pandas 2.1.4 and NumPy 1.22.4. Found", *versions)
                sys.exit(3)

            class Invalid(Exception):
                pass

            def header(path, delimiter):
                with open(path, encoding='cp1252', newline='') as stream:
                    cols = next(csv.reader(stream, delimiter=delimiter))
                if not all(cols) or len(cols) != len(set(cols)) or 'eid' not in cols:
                    raise Invalid("Require distinct nonempty headers including eid")
                return cols

            def ehr(path):
                fields = ['eid','data_provider','event_dt','read_2','read_3']
                if not set(fields).issubset(header(path, '\\t')):
                    raise Invalid("Provide eid, data_provider, event_dt, read_2 and read_3")
                reader = pc.open_csv(path,
                    read_options=pc.ReadOptions(block_size=task['block'], encoding='cp1252', use_threads=True),
                    parse_options=pc.ParseOptions(delimiter='\\t'),
                    convert_options=pc.ConvertOptions(include_columns=fields, strings_can_be_null=True,
                        auto_dict_encode=True, column_types={'value1':pa.string(),'value2':pa.string()},
                        timestamp_parsers=['%d/%m/%Y']))
                if not pa.types.is_integer(reader.schema.field('eid').type):
                    raise Invalid("Supply integer clinical eid values. Inspect the first record block")
                if not pa.types.is_timestamp(reader.schema.field('event_dt').type):
                    print("event_dt was not inferred as a timestamp")
                rows = parts = 0
                for part, batch in enumerate(reader):
                    table = pa.Table.from_batches([batch])
                    if table.column('eid').null_count:
                        raise Invalid("Missing eid in clinical data")
                    pq.write_table(table, f'part-{part}.parquet', use_dictionary=['read_2','read_3'], write_statistics=False)
                    rows += table.num_rows
                    parts += 1
                if not rows:
                    raise Invalid("Supply clinical records after the header")
                return rows, rows, parts, 0

            def ukb(path):
                names = header(path, ',')
                if names[0] != 'eid':
                    raise Invalid("Put eid first in the cohort CSV")
                kinds = {}
                with open(task['schema'], encoding='utf-8', newline='') as stream:
                    for row in csv.DictReader(stream, delimiter='\\t'):
                        code, kind = int(row['field_id']), int(row['value_type'])
                        if code in kinds or kind not in (11,21,22,31,41,51,61,101):
                            raise Invalid("Supply each field_id once with a supported value_type")
                        kinds[code] = kind
                types, dates, dropped = {'eid':'int64'}, [], []
                for name in names[1:]:
                    kind = kinds.get(int(name.split('-')[0]))
                    if name == '393-0.0' or kind is None:
                        dropped.append((name, 'excluded_by_milton' if name == '393-0.0' else 'no_schema'))
                    elif kind in (51,61):
                        dates.append(name)
                    else:
                        types[name] = 'float64' if kind in (11,31) else pd.StringDtype()
                if dropped:
                    with open('omitted.tsv','w',newline='') as f:
                        writer = csv.writer(f,delimiter='\\t',lineterminator='\\n')
                        writer.writerow(['field','reason'])
                        writer.writerows(dropped)
                if len(types) + len(dates) <= 1:
                    raise Invalid("No cohort fields selected. Check field_id and value_type")
                df = pd.read_csv(path, names=names, usecols=list(types)+dates, skiprows=1, header=None,
                                 dtype=types, parse_dates=dates, low_memory=True, encoding='cp1252')
                if not len(df) or not isinstance(df.index, pd.RangeIndex):
                    raise Invalid("Check cohort rows and CSV field counts")
                if any(not pd.api.types.is_datetime64_any_dtype(df[x]) and df[x].notna().any() for x in dates):
                    raise Invalid("Check date and time fields for a consistent supported format")
                pq.write_table(pa.Table.from_pandas(df), 'part-0.parquet', use_dictionary=False, write_statistics=False)
                return len(df), len(df), 1, len(dropped)

            def order(path):
                match = re.fullmatch(r'part-([0-9]+)\\.parquet',Path(path).name)
                return (0, int(match[1]), path) if match else (1, 0, path)

            def project(files):
                exclude = set()
                if 'exclude' in task:
                    with open(task['exclude'], encoding='utf-8') as f:
                        for line in f:
                            if not line.strip().isdigit():
                                raise Invalid("Supply one integer eid per line without a header")
                            exclude.add(int(line))
                columns = sorted(['eid'] + task['columns'])
                before = after = 0
                with open('cohort.tsv', 'w', newline='', encoding='utf-8') as out:
                    for i, path in enumerate(sorted(files, key=order)):
                        if not set(columns).issubset(pq.read_schema(path).names):
                            raise Invalid("Requested columns or eid absent in a Parquet file")
                        frame = pq.read_table(path, columns=columns).to_pandas(
                            integer_object_nulls=True, date_as_object=False, timestamp_as_object=False,
                            strings_to_categorical=True, ignore_metadata=True, self_destruct=True)
                        for name in frame:
                            if pd.api.types.is_datetime64_any_dtype(frame[name].dtype):
                                frame[name] = frame[name].astype('datetime64[ns]')
                        if frame.eid.isna().any() or not pd.api.types.is_integer_dtype(frame.eid):
                            raise Invalid("Require a non-null integer eid column")
                        before += len(frame)
                        frame.set_index('eid', inplace=True)
                        if exclude:
                            frame = frame.drop(exclude, errors='ignore')
                        frame.to_csv(out, sep='\\t', header=i==0, lineterminator='\\n')
                        after += len(frame)
                return before, after, len(files), 0

            try:
                task = json.loads(Path('task.json').read_text(encoding='utf-8'))
                mode, files = task['mode'], task['files']
                # Keep record values out of diagnostic logs, including pandas conversion warnings.
                warnings.simplefilter('error')
                result = project(files) if mode == 'project' else (ehr if mode == 'ehr' else ukb)(files[0])
                with open('summary.tsv','w', newline='') as f:
                    writer = csv.writer(f,delimiter='\\t',lineterminator='\\n')
                    writer.writerow(['python','pyarrow','pandas','numpy','input_rows','output_rows','parts','omitted'])
                    writer.writerow(versions + list(result))
            except Invalid as ex:
                print(ex)
                sys.exit(2)
            except Exception as ex:
                print(type(ex).__name__, "Check field types, dates, file format, block size and available space.")
                sys.exit(2)
            """;
}
