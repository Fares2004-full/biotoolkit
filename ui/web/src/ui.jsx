import { useState } from "react";

export function useApi(path) {
  const [state, setState] = useState({ data: null, error: "", busy: false });
  async function run(body) {
    setState((s) => ({ ...s, busy: true, error: "" }));
    try {
      const res = await fetch(`/api/${path}`, {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify(body),
      });
      const data = await res.json();
      setState(res.ok ? { data, error: "", busy: false } : { data: null, error: data.error, busy: false });
    } catch {
      setState({ data: null, error: "Cannot reach the server. Is `python ui/server.py` running?", busy: false });
    }
  }
  return [state, run];
}

export const numbers = (text) => text.split(/[\s,]+/).filter(Boolean).map(Number);

export function Field({ label, children, wide }) {
  return (
    <label className={wide ? "field wide" : "field"}>
      <span>{label}</span>
      {children}
    </label>
  );
}

export function Form({ onSubmit, busy, action, children }) {
  return (
    <form className="card form" onSubmit={(e) => { e.preventDefault(); onSubmit(); }}>
      {children}
      <button disabled={busy}>{busy ? "Running…" : action}</button>
    </form>
  );
}

export function Card({ title, children }) {
  return (
    <section className="card">
      <h2>{title}</h2>
      {children}
    </section>
  );
}

export const Error = ({ message }) => (message ? <p className="error" role="alert">⚠ {message}</p> : null);

export const Output = ({ text }) => (
  <details className="card">
    <summary>Text output (same as the CLI)</summary>
    <pre>{text}</pre>
  </details>
);

export const Stat = ({ label, value }) => (
  <div className="stat">
    <span>{label}</span>
    <strong>{value}</strong>
  </div>
);
