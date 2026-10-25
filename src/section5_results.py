"""Write the results document (LaTeX): the separation problem, the three formulations and, for each formulation,
Tables 1-3 in the layout of the paper with branch-and-bound nodes and the published values next to every row.

    python src/section5_results.py [--out results/section5]

Every number is computed from <out>; the published values are those transcribed in section5_report.py.
"""

import argparse
import datetime
from pathlib import Path

import section5_experiments as s5
import section5_report as rep
from section5_report import PAPER_T1, PAPER_T23, big, fill, num

TITLE = {"sos2_gurobi": "(F1) SOS2 formulation", "bigm_gurobi": "(F2) Big-M formulation",
         "bigm_gurobi_three_constraints": "(F3) Big-M formulation with three additional constraints"}
TAG = {"sos2_gurobi": "(F1)", "bigm_gurobi": "(F2)", "bigm_gurobi_three_constraints": "(F3)"}
T1_KEYS = [(n, R) for n in s5.T1_N for R in s5.T1_R]
ROWS = {2: s5.T2_ROWS, 3: s5.T3_ROWS}

PREAMBLE = r"""\documentclass[11pt,a4paper]{article}
\usepackage[margin=1in]{geometry}
\usepackage{booktabs}
\usepackage{multirow}
\usepackage{amsmath}
\usepackage{amssymb}
\usepackage{array}
\usepackage{graphicx}
\usepackage{caption}
\usepackage[section]{placeins}
\usepackage{underscore}
\usepackage{xurl}
\usepackage[hidelinks]{hyperref}
\counterwithin{table}{section}

\title{Results of the Re-run of Section~5 of Goldberg, Poss and Marmor (2026)\\[6pt]
\large Tables~1--3 for three Gurobi formulations of the separation problem, with the published values}
\author{Daniel Rokach}
\date{<<DATE>>}

\begin{document}
\maketitle
"""

INTRO = r"""
\section{About this document}
This document collects the complete results of the re-run of the computational study (Section~5) of Goldberg, Poss
and Marmor~\cite{GPM2026} with three mixed-integer formulations of the separation problem, all solved by Gurobi.
Section~\ref{sec:sep} recalls the separation problem, Section~\ref{sec:alg} the three formulations and
Section~\ref{sec:setup} the setup and the meaning of every column. Section~\ref{sec:paper} reproduces the published
Tables~1--3. Sections~\ref{sec:F1}--\ref{sec:F3} give, for each formulation, Tables~1, 2 and~3 in the layout of the
paper, with the number of branch-and-bound nodes added and the published values repeated in the last columns, so that
every row can be compared with the paper directly. Section~\ref{sec:side} puts the three formulations and the paper
side by side.

The companion report \texttt{section5\_report.pdf} (``the report'') contains the proofs that the three formulations are
exact, the validation of the implementation and the analysis of the differences to the paper. Tables of this
document are numbered by section (Table~\ref{tab:F1-1} is the first table of Section~\ref{sec:F1}); ``paper Table~2''
always means Table~2 of~\cite{GPM2026}, in the version of August 10, 2026.
"""

SEPARATION = r"""
\section{The separation problem}\label{sec:sep}
\paragraph{Robust extensible bin packing.} There are $m$ items with nominal sizes $\bar a_i$ and maximal deviations
$\hat a_i$, and $n$ bins of capacity $V$; filling bin $j$ beyond $V$ costs $c_j$ per unit. The sizes are
$\bar a_i+a_i$ with $a$ in the budgeted uncertainty set
\begin{equation*}
  U_\Omega=\Bigl\{a\in\mathbb{R}^m:\ 0\le a_i\le\hat a_i\ (i\in[m]),\ \sum_{i=1}^m a_i\le\Omega\Bigr\}.
\end{equation*}
Algorithm~1 of the paper (row-and-column generation) alternates a master problem, which assigns the items to bins
($y_j=1$ if bin $j$ is open, $z_{ij}=1$ if item $i$ is in bin $j$) against a finite set of scenarios
$\widetilde U_\Omega\subset U_\Omega$ and returns $(y^*,z^*,\theta^*)$, with the \emph{separation problem}
\begin{equation*}
  \eta^*=\max_{a\in U_\Omega}\ \sum_{j=1}^n c_j\Bigl(\sum_{i=1}^m z^*_{ij}(\bar a_i+a_i)-Vy^*_j\Bigr)_+ ,
  \tag{SEP}
\end{equation*}
the worst-case overtime cost of the assignment. If $\eta^*>\theta^*$, a maximiser $a^*$ is added to
$\widetilde U_\Omega$ and the master problem is solved again (Proposition~1 of the paper); otherwise the assignment
is robust and, once the master gap has been tightened from $\tau_0$ to $\tau_1$, the algorithm stops.

\paragraph{The two-piece convex knapsack problem (2PCK).} For an integral assignment, let $B_j$ be the items in bin
$j$. By Observation~1 of the paper, (SEP) is
\begin{equation*}
  P^*=\max\Bigl\{\sum_{j=1}^n p_j(x_j):\ \sum_{j=1}^n x_j\le\Omega,\ \ 0\le x_j\le u_j\ (j\in[n])\Bigr\},\qquad
  p_j(x)=(\gamma_j+\beta_jx)_+ ,
  \tag{2PCK}
\end{equation*}
with $\gamma_j=c_j\bigl(\sum_{i\in B_j}\bar a_i-V\bigr)$, $\beta_j=c_j$ and $u_j=\sum_{i\in B_j}\hat a_i$: the
adversary distributes the budget $\Omega$ over the bins, $x_j$ being the deviation given to bin $j$. Bins already over
capacity ($\gamma_j>0$) contribute the constant $\kappa_j=\gamma_j$, which is taken out of the maximisation
($\eta^*=\sum_j\kappa_j+P^*$ with $\gamma_j$ replaced by $\min\{\gamma_j,0\}$). For $\gamma_j\le0$,
\begin{equation*}
  p_j(x)=\beta_j\,(x-b_j)_+\quad(0\le x\le u_j),\qquad b_j=\min\{-\gamma_j/\beta_j,\ u_j\},\qquad
  \bar p_j=p_j(u_j)=\beta_j(u_j-b_j):
\end{equation*}
function $j$ is $0$ up to the \emph{kink} $b_j$ (the free capacity of bin $j$) and then grows with slope $\beta_j$ up
to $u_j$. $J=\{j:\bar p_j>0\}$ denotes the functions that can earn a profit. The 2PCK is NP-hard (Theorem~2 of the
paper), and some optimal solution fills every function either not at all or completely, except at most one
(Observation~2 of the paper).

\paragraph{Where the 2PCK is solved.}
\begin{itemize}
  \item \textbf{Table 1} solves random 2PCK instances alone, generated as in Section~5.1 of the paper: $n$ functions
        with $\bar p_j\in(0,R)$, $u_j=\bar p_j+R/10$, kink $b_j=\bar x_j=u_j-1$ (so $\beta_j=\bar p_j$) and
        $\Omega=\lceil\frac{5+3i}{101}\sum_ju_j\rceil$, $i=1,\dots,30$, for $n\in\{100,250,500\}$ and
        $R\in\{10^2,10^3,10^4\}$.
  \item \textbf{Tables 2 and 3} run Algorithm~1, which solves one 2PCK per iteration, with $n=12$ functions (one per
        bin) and equal slopes $\beta_j=c$.
\end{itemize}
The paper solves the 2PCK with its dynamic programs (Algorithm~2 in Table~1, the $\Omega$-DP of its Appendix~A in
Tables~2 and~3) and, for comparison, with the SOS formulation~(16) in Gurobi. This study solves it with the three
formulations of Section~\ref{sec:alg}.
"""

FORMULATIONS = r"""
\section{The three formulations}\label{sec:alg}
All three formulations take the instance as breakpoints $(0,b_j,u_j)$ with values $(0,0,\bar p_j)$, are solved by
Gurobi, and report the completely filled functions and at most one partially filled function, from which
Algorithm~1 builds the scenario $a^*$. All three are exact: their optimal value is $P^*$ (Section~5 of the report).

\subsection*{(F1) SOS2 formulation \texttt{sos2\_gurobi}: formulation (16) of the paper}
\begin{align*}
  \max\ & \sum_{j=1}^n\bar p_j\,t_{j3}\\
  \text{s.t. } & \sum_{j=1}^n\bigl(b_j\,t_{j2}+u_j\,t_{j3}\bigr)\le\Omega,\\
  & t_{j1}+t_{j2}+t_{j3}=1,\quad (t_{j1},t_{j2},t_{j3})\ \text{is SOS-2},\quad t_{j1},t_{j2},t_{j3}\ge0
    \qquad(j\in[n]).
\end{align*}
The weights $t_{jk}$ belong to the breakpoints $x_{j1}=0$, $x_{j2}=b_j$, $x_{j3}=u_j$, so the budget of function $j$
is $x_j=b_jt_{j2}+u_jt_{j3}$. SOS-2 allows at most two non-zero weights, and they must be consecutive: $x_j$ lies
either on the flat piece ($t_{j3}=0$, profit $0$) or on the increasing piece ($t_{j1}=0$, profit
$\bar p_jt_{j3}=\beta_j(x_j-b_j)$). Gurobi enforces SOS-2 by branching. Size: $3n$ continuous variables, $n+1$
constraints, $n$ SOS-2 sets.

\subsection*{(F2) Big-M formulation \texttt{bigm\_gurobi}}
With $M_j=b_j$ and $\widehat M_j=u_j-b_j$:
\begin{align*}
  \max\ & \sum_{j\in J}\beta_j\,\hat x_j\\
  \text{s.t. } & \sum_{j\in J}\bigl(x_j+\hat x_j\bigr)\le\Omega,\\
  & b_j-x_j\le M_j\,z_j,\qquad \hat x_j\le\widehat M_j\,(1-z_j)\qquad(j\in J),\\
  & 0\le x_j\le b_j,\quad 0\le\hat x_j\le u_j-b_j,\quad z_j\in\{0,1\}\qquad(j\in J).
\end{align*}
$x_j$ is the budget spent on the flat piece $[0,b_j]$ and $\hat x_j$ the budget on the increasing piece, which earns
$\beta_j$ per unit. If $z_j=0$, the first big-M constraint forces $x_j=b_j$: the flat piece must be full before
$\hat x_j$ can be positive. If $z_j=1$, the second forces $\hat x_j=0$. $M_j$ and $\widehat M_j$ are the smallest
valid big-M values (the upper bounds of $x_j$ and $\hat x_j$). Size: $2|J|$ continuous and $|J|$ binary variables,
$2|J|+1$ constraints.

\subsection*{(F3) Big-M formulation with three additional constraints \texttt{bigm\_gurobi\_three\_constraints}}
(F2) together with binaries $\pi_j,\sigma_j$ ($j\in J$) and
\begin{alignat*}{2}
  &\text{(C1)}\qquad && u_j-b_j-\hat x_j\le(u_j-b_j)\,\pi_j \qquad (j\in J),\\
  &\text{(C2)}\qquad && \sum_{j\in J}(\pi_j+z_j)\le 2\Bigl(|J|-\sum_{j\in J}\sigma_j\Bigr)+1,\\
  &\text{(C3)}\qquad && x_j\le b_j\,\sigma_j \qquad (j\in J).
\end{alignat*}
(C1) forces $\pi_j=1$ unless function $j$ is completely filled; (C3) forces $x_j=0$ for an unused function
($\sigma_j=0$); (C2) then allows at most one used function that is not completely filled, which is the structure of
Observation~2 of the paper. In the project's specification and in the code, $\sigma_j$ is called $y_i$
(\texttt{y}). Size: $2|J|$ continuous and $3|J|$ binary variables, $4|J|+2$ constraints.
"""

SETUP = r"""
\section{Setup and the columns of the tables}\label{sec:setup}
Table~\ref{tab:setup} lists the settings of this study next to those of the paper. All runs were made between
<<START>> and <<END>> (UTC) on an AMD EPYC 9655P (96 cores) with Gurobi <<GRB>>, Pyomo and Python <<PY>>.

\begin{table}[htbp]
\centering
\small
\caption{Settings of this study and of the paper.}
\label{tab:setup}
\begin{tabular}{>{\raggedright\arraybackslash}p{3.6cm}>{\raggedright\arraybackslash}p{5.8cm}
                >{\raggedright\arraybackslash}p{5cm}}
\toprule
 & This study & Paper \\
\midrule
Table 1 instances & 270 instances of the paper's script ($n$, $R$ as above, $i=1,\dots,30$) & the same (identical
instances) \\
Table 1 solver & each formulation, Gurobi \texttt{Threads=1}, 1800~s limit, default gap & SOS (16), Gurobi with its
default of up to 32 threads (report, Section~9.1); DP single-threaded \\
Tables 2--3 data & Song et al.~\cite{SKL2018}, $a_{\max}=20$ (Table~2) and $100$ (Table~3), $m\in\{20,30,60,90\}$,
10 data files per row & the same \\
Separation in Algorithm~1 & (F1), (F2) or (F3), \texttt{Threads=32}, \texttt{MIPGap=0} (exact) & $\Omega$-DP
(Appendix~A of the paper) \\
Master problem & Gurobi, \texttt{Threads=32}, gap $\tau_0$ then $\tau_1$, warm start \texttt{VarHintVal} & the same
\\
Algorithm 1 time limit & 7200~s & 7200~s \\
Valid inequalities in Table~2 & (4),(5) & not stated (code default (4),(5)) \\
Gurobi version & <<GRB>> & 13.0.2 \\
\bottomrule
\end{tabular}
\end{table}

\paragraph{Columns.} For a table row, $T$ is the time limit (1800~s in Table~1, 7200~s in Tables~2 and~3) and a run
is \emph{at the limit} if it was stopped by $T$.
\begin{itemize}
  \item \textbf{Avg, Max}: mean and maximum elapsed time in seconds over the runs that finished before $T$.
  \item \textbf{Avg w/l (Avg w/lim)}: mean elapsed time over all runs of the row (30 in Table~1, 10 in Tables~2
        and~3), the runs at the limit counted with their time ($\approx T$).
  \item \textbf{Limit}: number of runs at the limit.
  \item \textbf{Iterations} (Tables~2 and~3): number of scenarios added by Algorithm~1; Avg over the 10 runs, Max.
  \item \textbf{Nodes}: Gurobi's \texttt{NodeCount}, the number of explored branch-and-bound nodes. In Table~1 it is
        the node count of the solve, Avg over the 30 runs and Max. In Tables~2 and~3 it is the sum of the node counts
        of all separation calls of a run (one call per iteration), Avg over the 10 runs and Max; the nodes of the
        master problem are not included.
  \item \textbf{Paper}: the published values of the same row. Table~1: Avg w/l and Limit of the SOS column and Avg of
        the DP (Algorithm~2) column of paper Table~1. Tables~2 and~3: Avg w/lim, Iterations Avg and Limit of paper
        Tables~2 and~3.
\end{itemize}

\paragraph{What can be compared with the paper.} The rows, instances and parameters are those of the paper, but two
differences in the setup affect the comparison (report, Section~9):
\begin{itemize}
  \item \textbf{Table 1:} the paper's SOS times were measured with Gurobi's default number of threads, although the
        paper states one thread. The paper's own script, run on this machine, reproduces the published SOS column
        (<<SCRIPT_LIM>> runs at the limit, as in the paper); with one thread, as in this study, the SOS2 formulation
        (F1) is slower. The three formulations of this study all use one thread and are comparable with each other.
  \item \textbf{Tables 2 and 3:} the paper uses the $\Omega$-DP as separation. The authors' version of the
        repository (identical to its \texttt{main} branch) lets Algorithm~1 stop before the worst case is reached in
        <<AUTH_UNDER>> of <<AUTH_N>> test runs, and the current version needs more iterations than published; the
        published Tables~2 and~3 could not be reproduced with either. Differences in iterations and time to the paper
        therefore reflect the separation method and the code version, not only the formulation. The three
        formulations of this study were run with the same code, data and settings, and all three are exact.
\end{itemize}
"""

PUBLISHED = r"""
\section{The published tables}\label{sec:paper}
Tables~\ref{tab:P1}--\ref{tab:P3} reproduce Tables~1--3 of the paper (transcribed from the manuscript of August 10,
2026; the values satisfy $\text{Avg w/l}=\frac{(N-\text{Limit})\,\text{Avg}+\text{Limit}\cdot T}{N}$ with
$T\approx1800$~s or $7200$~s in every row with a limit). In paper Table~1 the DP columns have no runs at the limit.

<<P1>>

<<P2>>

<<P3>>
"""

ALGO = r"""
\section{Results of <<TITLE>>}\label{sec:<<KEY>>}
Tables~\ref{tab:<<KEY>>-1}, \ref{tab:<<KEY>>-2} and~\ref{tab:<<KEY>>-3} correspond to paper Tables~1, 2 and~3; the
formulation is described in Section~\ref{sec:alg}.
\begin{itemize}
  \item \textbf{Table 1 (2PCK alone).} <<T1_TEXT>>
  \item \textbf{Table 2 (Algorithm 1, $a_{\max}=20$).} <<T2_TEXT>>
  \item \textbf{Table 3 (Algorithm 1, $a_{\max}=100$, $\tau_0=0.2$).} <<T3_TEXT>>
\end{itemize}

<<TAB1>>

<<TAB2>>

<<TAB3>>
\clearpage
"""

SIDE = r"""
\section{The three formulations and the paper side by side}\label{sec:side}
Table~\ref{tab:side1} compares Avg w/l and the number of runs at the limit in Table~1, and
Tables~\ref{tab:compare2} and~\ref{tab:compare3} compare Avg w/lim, iterations and runs at the limit in Tables~2
and~3. Table~\ref{tab:totals} sums the measured time of each table; for the paper it is computed from the published
Avg w/l values (30 or 10 runs per row).

<<SIDE1>>

<<CMP2>>

<<CMP3>>

<<TOTALS>>

\paragraph{Summary.}
\begin{itemize}
  \item On the 2PCK alone (Table~1), with one thread each, both big-M formulations solve every instance within
        <<BIGM_MAX>>~s, whereas the SOS2 formulation reaches the 1800~s limit on <<F1_LIM>> of 270 instances; (F2)
        has a smaller Avg w/l than the published DP in <<F2_BELOW_DP>> of the 9 rows.
  \item Inside Algorithm~1 (Tables~2 and~3) the separation problems are small (12 functions) and the formulation
        changes the running time only through the optimal scenario it returns; summed over all runs of Tables~2
        and~3, (F1) took <<H1>>~h, (F2) <<H2>>~h and (F3) <<H3>>~h, and no formulation is significantly faster run
        by run (report, Section~8).
  \item The published Tables~2 and~3 were obtained with the $\Omega$-DP and could not be reproduced with the code of
        the repository; compare their rows with care (Section~\ref{sec:setup}).
\end{itemize}

\section*{Acknowledgment}
The code of this study and this document were prepared with the assistance of GitHub Copilot (agent mode in Visual
Studio Code) using the language model Claude Opus 5.5. All numbers are computed by \texttt{src/section5\_results.py}
from the stored results in \texttt{results/section5}.

\begin{thebibliography}{9}
\bibitem{GPM2026} N.~Goldberg, M.~Poss and Y.~N.~Marmor. Robust extensible bin packing and a convex knapsack problem.
  Manuscript, August 10, 2026.
\bibitem{SKL2018} G.~Song, D.~Kowalczyk and R.~Leus. The robust machine availability problem -- bin packing under
  uncertainty. \emph{IISE Transactions}, 50(11):997--1012, 2018.
\end{thebibliography}
\end{document}
"""


# ---------------------------------------------------------------- tables

def table_env(label, caption, spec, head, rows, note=None, resize=False):
    lines = [r"\begin{table}[htbp]", r"\centering", r"\small", r"\setlength{\tabcolsep}{4pt}",
             r"\caption{%s}" % caption, r"\label{%s}" % label]
    lines += [r"\resizebox{\textwidth}{!}{%"] if resize else []
    lines += [r"\begin{tabular}{%s}" % spec, r"\toprule"] + head + [r"\midrule"] + rows + [r"\bottomrule",
                                                                                         r"\end{tabular}"]
    lines += ["}"] if resize else []
    lines += [note] if note else []
    return "\n".join(lines + [r"\end{table}"])


def r_tex(R):
    return s5.R_TEX[R]


def paper_table1():
    head = [r"$n$ & $R$ & \multicolumn{4}{c}{SOS} & \multicolumn{2}{c}{DP (Algorithm 2)} & "
            r"\multicolumn{2}{c}{$\Omega$-DP (Appendix A)} \\",
            r"\cmidrule(lr){3-6} \cmidrule(lr){7-8} \cmidrule(lr){9-10}",
            r" & & Avg & Max & Avg w/l & Limit & Avg & Max & Avg & Max \\"]

    def cells(key):
        sos, dp, odp = PAPER_T1[key]
        return [num(v) for v in sos[:3]] + [str(sos[3])] + [num(v) for v in dp + odp]

    return table_env("tab:P1", r"Paper Table~1: elapsed time in seconds for the SOS formulation (16) solved with "
                     r"Gurobi and for the DP methods, $R=10^2,10^3,10^4$, 1800~s time limit, 30 instances per row.",
                     "ll rrrr rr rr", head, t1_rows(cells))


def t1_rows(cells):
    rows = []
    for k, (n, R) in enumerate(T1_KEYS):
        if k and k % 3 == 0:
            rows.append(r"\midrule")
        lead = r"\multirow{3}{*}{%d}" % n if k % 3 == 0 else ""
        rows.append(" & ".join([lead, r_tex(R)] + cells((n, R))) + r" \\")
    return rows


def t23_rows(table, cells):
    rows = []
    for k, row in enumerate(ROWS[table]):
        if k and k % 3 == 0:
            rows.append(r"\midrule")
        lead = r"\multirow{3}{*}{%d}" % row[0] if k % 3 == 0 else ""
        rows.append(" & ".join([lead, str(row[1]), str(row[2])] + cells(row)) + r" \\")
    return rows


def t23_head(table):
    return r"$m$ & $\tau_0$ & $\tau_1$" if table == 2 else r"$m$ & $\tau_1$ & Ineq."


def paper_table23(table):
    head = [t23_head(table) + r" & \multicolumn{3}{c}{Elapsed Time} & \multicolumn{2}{c}{Iterations} & Limit \\",
            r"\cmidrule(lr){4-6} \cmidrule(lr){7-8}",
            r" & & & Avg & Max & Avg w/lim & Avg & Max & \\"]

    def cells(row):
        p = PAPER_T23[(table, row)]
        return [num(p[0]), num(p[1]), num(p[2]), num(p[3], 1), str(p[4]), str(p[5])]

    caption = (r"Paper Table~2: elapsed time in seconds for Algorithm~1 with the $\Omega$-DP (Song et al.\ data, "
               r"$a_{\max}=20$, $c=1.5/V$), 10 runs per row." if table == 2 else
               r"Paper Table~3: elapsed time in seconds for Algorithm~1 with the $\Omega$-DP on the harder instances "
               r"($a_{\max}=100$, $\tau_0=0.2$, two-hour limit), 10 runs per row.")
    return table_env("tab:P%d" % table, caption, "lll rrr rr r", head, t23_rows(table, cells))


def algo_table1(alg, f):
    a = s5.tex_name(alg)
    head = [r"$n$ & $R$ & \multicolumn{4}{c}{Time (s)} & \multicolumn{2}{c}{Nodes} & \multicolumn{3}{c}{Paper} \\",
            r"\cmidrule(lr){3-6} \cmidrule(lr){7-8} \cmidrule(lr){9-11}",
            r" & & Avg & Max & Avg w/l & Limit & Avg & Max & SOS Avg w/l & SOS Limit & DP Avg \\"]

    def cells(key):
        s, (sos, dp, _) = f["s1"][(alg,) + key], PAPER_T1[key]
        return ([s5.fmt(s["avg"]), s5.fmt(s["max"]), s5.fmt(s["avg_wl"]), str(s["limit"])] + s5.node_cells(s)
                + [num(sos[2]), str(sos[3]), num(dp[0])])

    caption = (r"Table~1 with \texttt{%s}: elapsed time in seconds on the 2PCK instances of paper Table~1 "
               r"($R=10^2,10^3,10^4$, 30 instances per row, 1800~s limit, one Gurobi thread) and Gurobi "
               r"branch-and-bound nodes. Paper: the SOS and DP values of paper Table~1." % a)
    return table_env("tab:%s-1" % TAG[alg][1:3], caption, "ll rrrr rr rrr", head, t1_rows(cells))


def algo_table23(table, alg, f):
    a = s5.tex_name(alg)
    head = [t23_head(table) + r" & \multicolumn{3}{c}{Elapsed Time} & \multicolumn{2}{c}{Iterations} & "
            r"\multicolumn{2}{c}{Nodes} & Limit & \multicolumn{3}{c}{Paper} \\",
            r"\cmidrule(lr){4-6} \cmidrule(lr){7-8} \cmidrule(lr){9-10} \cmidrule(lr){12-14}",
            r" & & & Avg & Max & Avg w/lim & Avg & Max & Avg & Max & & Avg w/lim & It. & Limit \\"]

    def cells(row):
        s, p = f["s23"][(table, alg, row)], PAPER_T23[(table, row)]
        return s5.t23_cells(s)[0].split(" & ") + [num(p[2]), num(p[3], 1), str(p[5])]

    if table == 2:
        caption = (r"Table~2 with \texttt{%s}: elapsed time in seconds for Algorithm~1 (Song et al.\ data, "
                   r"$a_{\max}=20$, $c=1.5/V$, inequalities (4),(5)), 10 runs per row, 7200~s limit. Nodes: "
                   r"branch-and-bound nodes of the separation problems, summed over the iterations of a run. Paper: "
                   r"the values of paper Table~2." % a)
    else:
        caption = (r"Table~3 with \texttt{%s}: elapsed time in seconds for Algorithm~1 on the harder instances "
                   r"($a_{\max}=100$, $\tau_0=0.2$), 10 runs per row, 7200~s limit. Nodes: branch-and-bound nodes of "
                   r"the separation problems, summed over the iterations of a run. Paper: the values of paper "
                   r"Table~3." % a)
    stats = [f["s23"][(table, alg, row)] for row in ROWS[table]]
    note = s5.PARTIAL_NODES_NOTE if s5.partial_nodes(stats) else None
    return table_env("tab:%s-%d" % (TAG[alg][1:3], table), caption, "lll rrr rr rr r rrr", head,
                     t23_rows(table, cells), note, resize=True)


def side_table1(f):
    head = [r"$n$ & $R$ & \multicolumn{3}{c}{Paper} & \multicolumn{2}{c}{(F1) SOS2} & \multicolumn{2}{c}{(F2) Big-M} "
            r"& \multicolumn{2}{c}{(F3) Big-M+3} \\",
            r"\cmidrule(lr){3-5} \cmidrule(lr){6-7} \cmidrule(lr){8-9} \cmidrule(lr){10-11}",
            r" & & SOS Avg w/l & SOS Lim. & DP Avg & Avg w/l & Lim. & Avg w/l & Lim. & Avg w/l & Lim. \\"]

    def cells(key):
        sos, dp, _ = PAPER_T1[key]
        out = [num(sos[2]), str(sos[3]), num(dp[0])]
        for alg in s5.ALGORITHMS:
            s = f["s1"][(alg,) + key]
            out += [num(s["avg_wl"]), str(s["limit"])]
        return out

    rows = t1_rows(cells) + [r"\midrule", r"\multicolumn{2}{l}{Total Lim.} & & %d & & & %d & & %d & & %d \\" % (
        f["t1_paper_limits"], *(f["t1_limits"][a] for a in s5.ALGORITHMS))]
    return table_env("tab:side1", r"Table~1 side by side: Avg w/l in seconds and runs at the 1800~s limit (out of 30) "
                     r"of the paper (SOS, and Avg of the DP) and of the three formulations (one Gurobi thread).",
                     "ll rrr rr rr rr", head, rows)


def totals_table(f):
    paper = [sum(30 * PAPER_T1[k][0][2] for k in T1_KEYS) / 3600, f["t1_paper_limits"]]
    for table in (2, 3):
        paper += [sum(10 * PAPER_T23[(table, r)][2] for r in ROWS[table]) / 3600,
                  sum(PAPER_T23[(table, r)][5] for r in ROWS[table])]
    head = [r" & \multicolumn{2}{c}{Table 1} & \multicolumn{2}{c}{Table 2} & \multicolumn{2}{c}{Table 3} \\",
            r"\cmidrule(lr){2-3} \cmidrule(lr){4-5} \cmidrule(lr){6-7}",
            r" & Hours & Limit & Hours & Limit & Hours & Limit \\"]
    rows = [r"Paper (SOS; $\Omega$-DP) & %.2f & %d & %.1f & %d & %.1f & %d \\" % tuple(paper)]
    for alg in s5.ALGORITHMS:
        rows.append(r"%s \texttt{%s} & %.2f & %d & %.1f & %d & %.1f & %d \\" % (
            TAG[alg], s5.tex_name(alg), sum(r["elapsed"] for r in f["t1"] if r["alg"] == alg) / 3600,
            f["t1_limits"][alg], f["t23_hours"][(2, alg)], f["t23_limits"][(2, alg)], f["t23_hours"][(3, alg)],
            f["t23_limits"][(3, alg)]))
    return table_env("tab:totals", r"Total time in hours (sum over all runs of a table) and number of runs at the "
                     r"limit. Paper: computed from the published Avg w/l (Table~1: SOS column; Tables~2 and~3: "
                     r"$\Omega$-DP).", "l rr rr rr", head, rows)


# ---------------------------------------------------------------- text

def nodes_per_call(f, table, alg):
    runs = [r for r in f["t23"] if r["table"] == table and r["alg"] == alg and r.get("sep_nodes_total") is not None]
    return sum(r["sep_nodes_total"] for r in runs) / sum(r["sep_calls"] for r in runs)


def t1_text(alg, f):
    stats = [f["s1"][(alg,) + k] for k in T1_KEYS]
    lim = f["t1_limits"][alg]
    below_sos = sum(s["avg_wl"] < PAPER_T1[k][0][2] for s, k in zip(stats, T1_KEYS))
    below_dp = sum(s["avg_wl"] < PAPER_T1[k][1][0] for s, k in zip(stats, T1_KEYS))
    nodes = max(s["nodes_max"] for s in stats)
    if lim:
        text = (r"%s reaches the 1800~s limit on %d of the 270 instances (paper SOS: %d), and Gurobi explores up to "
                r"%s nodes for one instance. Its Avg w/l is below the published SOS value in %d of the 9 rows. "
                r"The published SOS times were measured with up to 32 threads; the paper's script reproduces "
                r"them on this machine, and all its %d instances at the limit are also at the limit here."
                % (TAG[alg], lim, f["t1_paper_limits"], big(nodes), below_sos, f["t1_script_limits"]))
    else:
        text = (r"%s solves all 270 instances, in at most %s~s, with at most %s nodes per instance. Its Avg w/l is "
                r"below the published SOS value in %d and below the published DP (Algorithm~2) value in %d of the "
                r"9 rows." % (TAG[alg], num(f["t1_max_solved"][alg]), big(nodes), below_sos, below_dp))
    return text


def t23_text(table, alg, f):
    rows = ROWS[table]
    stats = [f["s23"][(table, alg, r)] for r in rows]
    paper = [PAPER_T23[(table, r)] for r in rows]
    lim, plim = sum(s["limit"] for s in stats), sum(p[5] for p in paper)
    below = sum(s["avg_wl"] < p[2] for s, p in zip(stats, paper))
    ratio = [s["it_avg"] / p[3] for s, p in zip(stats, paper)]
    hours = f["t23_hours"][(table, alg)]
    phours = sum(10 * p[2] for p in paper) / 3600
    return (r"With %s as separation, Algorithm~1 reaches the 7200~s limit in %d of the %d runs (paper: %d). Its "
            r"Avg w/lim is below the published value in %d of the %d rows, and its average number of iterations is "
            r"%.1f to %.1f times the published one. A separation call explores %.2f branch-and-bound nodes on "
            r"average. All runs together took %.1f~h (paper: %.1f~h)."
            % (TAG[alg], lim, 10 * len(rows), plim, below, len(rows), min(ratio), max(ratio),
               nodes_per_call(f, table, alg), hours, phours))


def build(out):
    f = rep.collect(out)
    meta = f["meta"]
    parts = [fill(PREAMBLE, DATE=datetime.date.today().strftime("%B %d, %Y")), INTRO, SEPARATION, FORMULATIONS,
             fill(SETUP, START=f["started"].replace("T", " ")[:16], END=f["finished"].replace("T", " ")[:16],
                  GRB=meta["gurobi"], PY=meta["python"].split()[0], SCRIPT_LIM=f["t1_script_limits"],
                  AUTH_UNDER=f["dp_under"]["authors"], AUTH_N=f["dp_n"]["authors"]),
             fill(PUBLISHED, P1=paper_table1(), P2=paper_table23(2), P3=paper_table23(3))]
    for alg in s5.ALGORITHMS:
        parts.append(fill(ALGO, TITLE=r"%s: \texttt{%s}" % (TITLE[alg], s5.tex_name(alg)), KEY=TAG[alg][1:3],
                          T1_TEXT=t1_text(alg, f), T2_TEXT=t23_text(2, alg, f), T3_TEXT=t23_text(3, alg, f),
                          TAB1=algo_table1(alg, f), TAB2=algo_table23(2, alg, f), TAB3=algo_table23(3, alg, f)))
    hours = {"H%d" % (k + 1): "%.1f" % f["alg1_hours"][a] for k, a in enumerate(s5.ALGORITHMS)}
    parts.append(fill(SIDE, SIDE1=side_table1(f), CMP2="\n".join(rep.compare_table23(2, f["s23"])),
                      CMP3="\n".join(rep.compare_table23(3, f["s23"])), TOTALS=totals_table(f),
                      BIGM_MAX=num(max(f["t1_max_solved"][a] for a in s5.ALGORITHMS[1:])),
                      F1_LIM=f["t1_limits"]["sos2_gurobi"], F2_BELOW_DP=f["t1_bigm_below_dp"], **hours))
    return "\n".join(parts)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", default=str(s5.DEFAULT_OUT))
    args = parser.parse_args()
    out = Path(args.out)
    (out / "report").mkdir(exist_ok=True)
    path = out / "report" / "section5_results.tex"
    s5.write_text_atomic(path, build(out))
    print("wrote", path)


if __name__ == "__main__":
    main()
