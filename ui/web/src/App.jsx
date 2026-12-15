import { useState } from "react";
import { GcPlot, MotifLogo, Permutation, RestrictionMap } from "./charts.jsx";
import { Card, Error, Field, Form, Output, Stat, numbers, useApi } from "./ui.jsx";

const FASTA = `>seq1
ATGCGTACGTTAGCGAATTCGGATCCTTAGCATCGATCGGAATTCTTAGGCATCGATCCGATTACGGATCGA
TCGATCGGCTAAGCTTAGCATCGATGCATCGATCG
>seq2
TTAGCATCGGATCCGATCGAATTCGGCTAGCTAGGATCGATTTAGCATCGATCGATGCATGCCGATCGTAGC`;

const MOTIFS = `ATGCGTACGTTAGCATC
TTAGCATCGGATCCGAT
GGATCGATCCGATTACG
CATGCATGCTTAGCGAT
CGATCGTAGCATGCATC`;

const percent = (v) => `${(v * 100).toFixed(1)}%`;

// Text inputs plus a helper that binds a value to a named field.
function useFields(initial) {
  const [values, setValues] = useState(initial);
  const bind = (key) => ({
    value: values[key],
    onChange: (e) => setValues({ ...values, [key]: e.target.value }),
  });
  return [values, bind, setValues];
}

async function readFile(event, use) {
  const file = event.target.files[0];
  if (file) use(await file.text(), file.name);
}

function Sequence() {
  const [f, bind, setF] = useFields({ fasta: FASTA, enzyme: "GAATTC", cutOffset: 1, window: 20 });
  const [{ data, error, busy }, run] = useApi("sequence");
  return (
    <>
      <Form busy={busy} action="Analyze" onSubmit={() => run(f)}>
        <Field label="FASTA" wide><textarea rows="6" {...bind("fasta")} /></Field>
        <Field label="Or load a file"><input type="file" onChange={(e) => readFile(e, (fasta) => setF({ ...f, fasta }))} /></Field>
        <Field label="Enzyme site"><input {...bind("enzyme")} /></Field>
        <Field label="Cut offset"><input type="number" {...bind("cutOffset")} /></Field>
        <Field label="GC window"><input type="number" {...bind("window")} /></Field>
      </Form>
      <Error message={error} />
      {data && (
        <>
          {data.records.length > 1 && (
            <Card title="Records">
              <div className="chips">
                {data.records.map((r) => (
                  <button key={r.name} className={r.name === data.name ? "chip on" : "chip"}
                          onClick={() => run({ ...f, record: r.name })}>
                    {r.name} · {r.length} bp · {percent(r.gc)} GC
                  </button>
                ))}
              </div>
            </Card>
          )}
          <div className="stats">
            <Stat label="Length" value={`${data.length} bp`} />
            <Stat label="GC content" value={percent(data.gc)} />
            <Stat label="Hydrogen bonds" value={data.hydrogenBonds} />
            <Stat label="Sites found" value={data.sites.length} />
          </div>
          <Card title={`Restriction map: ${data.name}`}>
            <RestrictionMap {...data} />
            <p>Site positions (1-based): {data.sites.join(", ") || "none"}</p>
            <p>Fragment lengths: {data.fragments.join(", ")}</p>
          </Card>
          <Card title="GC content, sliding window">
            <GcPlot values={data.gcPlot} window={data.window} />
            <p>Richest window starts at {data.richest.start}: <code>{data.richest.sequence}</code> ({percent(data.richest.gc)})</p>
          </Card>
          <Card title="Reverse complement and protein">
            <code className="block">{data.reverseComplement}</code>
            <p>Protein from first ATG: <code>{data.protein || "no ATG found"}</code></p>
          </Card>
          <Output text={data.text} />
        </>
      )}
    </>
  );
}

function Mutation() {
  const [f, bind] = useFields({ original: "ATGGCTTTTTGA", mutated: "ATGGCTTAATGA" });
  const [{ data, error, busy }, run] = useApi("mutate");
  return (
    <>
      <Form busy={busy} action="Classify" onSubmit={() => run(f)}>
        <Field label="Original DNA" wide><input {...bind("original")} /></Field>
        <Field label="Mutated DNA" wide><input {...bind("mutated")} /></Field>
      </Form>
      <Error message={error} />
      {data && <Card title="Result"><p className="big">{data.text}</p></Card>}
    </>
  );
}

function Pdp() {
  const [f, bind] = useFields({ distances: "2 2 3 3 4 5 6 7 8 10" });
  const [{ data, error, busy }, run] = useApi("pdp");
  return (
    <>
      <Form busy={busy} action="Reconstruct" onSubmit={() => run({ distances: numbers(f.distances) })}>
        <Field label="Distance multiset" wide><input {...bind("distances")} /></Field>
      </Form>
      <Error message={error} />
      {data && (
        <>
          <Card title={`${data.solutions.length} restriction map(s)`}>
            {data.solutions.map((points) => (
              <RestrictionMap key={points.join()} origin={0} length={points.at(-1)} cutOffset={1}
                              sites={points.slice(1, -1)}
                              fragments={points.slice(1).map((p, i) => p - points[i])} />
            ))}
          </Card>
          <Output text={data.text} />
        </>
      )}
    </>
  );
}

function Motif() {
  const [f, bind] = useFields({ seqs: MOTIFS, length: 4 });
  const [{ data, error, busy }, run] = useApi("motif");
  return (
    <>
      <Form busy={busy} action="Search"
            onSubmit={() => run({ seqs: f.seqs.split(/\s+/).filter(Boolean), length: f.length })}>
        <Field label="Sequences, one per line" wide><textarea rows="6" {...bind("seqs")} /></Field>
        <Field label="Motif length"><input type="number" {...bind("length")} /></Field>
      </Form>
      <Error message={error} />
      {data && (
        <>
          <Card title="Motif logo (greedy search)">
            <MotifLogo columns={data.columns} info={data.info} />
            <p className="hint">Height = information content in bits.</p>
            <p>Consensus <code>{data.consensus}</code>, score {data.score}</p>
            <p>Motifs: <code>{data.motifs.join(" ")}</code></p>
          </Card>
          <Output text={data.text} />
        </>
      )}
    </>
  );
}

function Rearrange() {
  const [f, bind] = useFields({ permutation: "3 1 4 2 5" });
  const [{ data, error, busy }, run] = useApi("rearrange");
  return (
    <>
      <Form busy={busy} action="Sort" onSubmit={() => run({ permutation: numbers(f.permutation) })}>
        <Field label="Permutation of 1..n" wide><input {...bind("permutation")} /></Field>
      </Form>
      <Error message={error} />
      {data && (
        <>
          <Card title={`Simple reversal sort: ${data.reversals.length} step(s)`}>
            <Permutation start={data.start} steps={data.reversals} verb={(s) => `reverse(${s.from},${s.to})`} />
          </Card>
          <Card title={`Pancake sort: ${data.flips.length} flip(s)`}>
            <Permutation start={data.start} steps={data.flips} verb={(s) => `flip ${s.to}`} />
          </Card>
          <Output text={data.text} />
        </>
      )}
    </>
  );
}

function Pipeline() {
  const [f, bind, setF] = useFields({
    fasta: FASTA, label: "example.fasta", enzyme: "GAATTC", cutOffset: 1, motifLen: 4, window: 20, permutation: "",
  });
  const [{ data, error, busy }, run] = useApi("pipeline");
  const download = () => {
    const link = document.createElement("a");
    link.href = URL.createObjectURL(new Blob([data.text.endsWith("\n") ? data.text : data.text + "\n"]));
    link.download = "report.txt";
    link.click();
    URL.revokeObjectURL(link.href);
  };
  return (
    <>
      <Form busy={busy} action="Run pipeline" onSubmit={() => run({ ...f, permutation: numbers(f.permutation) })}>
        <Field label="FASTA" wide><textarea rows="6" {...bind("fasta")} /></Field>
        <Field label="Or load a file"><input type="file" onChange={(e) => readFile(e, (fasta, label) => setF({ ...f, fasta, label }))} /></Field>
        <Field label="Enzyme site"><input {...bind("enzyme")} /></Field>
        <Field label="Cut offset"><input type="number" {...bind("cutOffset")} /></Field>
        <Field label="Motif length"><input type="number" {...bind("motifLen")} /></Field>
        <Field label="Window"><input type="number" {...bind("window")} /></Field>
        <Field label="Permutation (optional)"><input {...bind("permutation")} /></Field>
      </Form>
      <Error message={error} />
      {data && (
        <Card title="report.txt">
          <button className="chip" onClick={download}>Download</button>
          <pre>{data.text}</pre>
        </Card>
      )}
    </>
  );
}

const TABS = {
  Sequence, Mutation, "Partial digest": Pdp, Motifs: Motif, Rearrangements: Rearrange, Pipeline,
};

export default function App() {
  const [tab, setTab] = useState("Sequence");
  return (
    <main>
      <header>
        <h1>BioKit</h1>
        <p>Integrated Bioinformatics Toolkit</p>
      </header>
      <nav>
        {Object.keys(TABS).map((name) => (
          <button key={name} className={name === tab ? "on" : ""} onClick={() => setTab(name)}>{name}</button>
        ))}
      </nav>
      {/* All tabs stay mounted so inputs and results survive switching. */}
      {Object.entries(TABS).map(([name, Tab]) => (
        <div key={name} hidden={name !== tab}><Tab /></div>
      ))}
    </main>
  );
}
