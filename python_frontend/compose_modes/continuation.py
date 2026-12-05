"""Bounded, fail-closed local branch continuation."""
from dataclasses import dataclass
import numpy as np
from scipy.optimize import linear_sum_assignment
from .mode_identity import ModeSample,IdentityError,need,profile_overlap,compare_subspaces

@dataclass
class IdentityReport:
    assignments:list
    ambiguities:list
    root_ids:dict
    scope:str="local profile continuity only; root and family status independent"

def _near(a,b,relative):
    scale=max(abs(a.omega),abs(b.omega),1e-30)
    return abs(a.omega-b.omega)<=max(5*(a.error+b.error),relative*scale)

def assign_step(previous,current,*,min_overlap=.9,margin=.06,max_relative_step=.2,
                near_relative=1e-5,max_dim=8):
    a=list(previous);b=list(current)
    need(len(a)<=32 and len(b)<=32 and 0<min_overlap<=1 and 0<margin<1 and
         0<max_relative_step<=2 and 0<near_relative<.1,"bounded assignment controls")
    need(all(isinstance(v,ModeSample) for v in a+b),"typed root samples")
    out=IdentityReport([],[],{"previous":[v.root_id for v in a],"current":[v.root_id for v in b]})
    def ambiguous(kind,aa,bb,**kw):
        out.ambiguities.append(dict(status="AMBIGUOUS_IDENTITY",kind=kind,previous=[v.root_id for v in aa],current=[v.root_id for v in bb],**kw))
    if len(set(out.root_ids["previous"]))!=len(a) or len(set(out.root_ids["current"]))!=len(b):
        ambiguous("DUPLICATE_ROOT_ID",a,b);return out
    if not a or not b:
        ambiguous("MISSING_PREDECESSOR" if not a else "MISSING_CANDIDATE",a,b);return out
    for sector,ell in sorted({(v.sector,v.ell) for v in a+b}):
        aa=[v for v in a if (v.sector,v.ell)==(sector,ell)]
        bb=[v for v in b if (v.sector,v.ell)==(sector,ell)]
        if not aa or not bb:ambiguous("SECTOR_WITHOUT_PARTNER",aa,bb);continue
        spaces={v.provenance.get("comparison_space") for v in aa+bb}
        if len(spaces)>1:
            ambiguous("PROFILE_SPACE_MISMATCH",aa,bb);continue
        if any(not v.validated or v.profile is None for v in aa+bb):
            ambiguous("UNVALIDATED_COMPETING_ROOT_OR_PROFILE",aa,bb);continue
        if any(not v.simple_line for v in aa+bb) or any(
            _near(v,w,near_relative) for group in (aa,bb) for i,v in enumerate(group) for w in group[i+1:]):
            # Conservative sector cluster: do not identify individual members
            # when a near-degenerate partner is present. Exact multiple root
            # with only one supplied vector cannot establish its eigenspace.
            if max(len(aa),len(bb))<=max_dim:
                try:z=compare_subspaces(np.column_stack([v.profile for v in aa]),np.column_stack([v.profile for v in bb]),max_dim=max_dim)
                except (ValueError,np.linalg.LinAlgError) as e:z=dict(status="AMBIGUOUS_IDENTITY",reason=str(e))
                if any(not v.simple_line for v in aa+bb):
                    z=dict(status="AMBIGUOUS_IDENTITY",reason="algebraic multiplicity does not supply independent vectors",comparison=z)
            else:z=dict(status="AMBIGUOUS_IDENTITY",reason="subspace dimension cap")
            ambiguous("DEGENERATE_SUBSPACE",aa,bb,subspace=z);continue
        scores=np.full((len(aa),len(bb)),-1.)
        for i,v in enumerate(aa):
            for j,w in enumerate(bb):
                if abs(w.omega-v.omega)>max_relative_step*max(abs(v.omega),1e-30):continue
                try:scores[i,j]=profile_overlap(v.profile,w.profile)
                except (IdentityError,np.linalg.LinAlgError):continue
        # Dummy columns permit unmatched previous modes. Optimize only
        # physically admitted edges, not nearest frequency.
        c=np.where(scores>=min_overlap,scores,-1.)
        aug=np.column_stack([c,np.zeros((len(aa),len(aa)))])
        ii,jj=linear_sum_assignment(-aug)
        matched=set()
        for i,j in zip(ii,jj):
            if j>=len(bb) or c[i,j]<min_overlap:
                ambiguous("NO_ADMISSIBLE_MATCH",[aa[i]],bb,overlaps=scores[i]);continue
            sr=scores[i,j];row=np.delete(scores[i],j);col=np.delete(scores[:,j],i)
            gap=sr-max(0.,float(max(row,default=-1.)),float(max(col,default=-1.)))
            if gap<margin:
                ambiguous("COMPETING_OVERLAPS",[aa[i]],bb,overlaps=scores[i],gap=gap);continue
            matched.add(j)
            out.assignments.append(dict(previous=aa[i].root_id,current=bb[j].root_id,
                 overlap=float(sr),margin=float(gap),relative_step=float(abs(bb[j].omega-aa[i].omega)/max(abs(aa[i].omega),1e-30)),
                 status="CONTINUOUS_LOCAL_BRANCH",family=None,sector=sector,ell=ell,
                 competing_scores_row=scores[i].copy(),competing_scores_column=scores[:,j].copy()))
        for j,v in enumerate(bb):
            if j not in matched:ambiguous("UNASSIGNED_CURRENT",aa,[v])
    return out

def continue_branch(parameter_path,budget_or_solver=None,*,budget=16,solver=None,**kw):
    """Call explicit solver at each fixed path point, then match.
    budget bounds parameter points, underlying solver owns operator budget.
    No adaptive infinite retry or missing-predecessor jump.
    """
    if solver is None:solver=budget_or_solver
    path=tuple(parameter_path)
    need(callable(solver) and type(budget) is int and 1<=len(path)<=budget<=64,"continuation budget")
    need(all(np.isfinite(t) for t in path) and len(set(path))==len(path),"unique finite path points")
    rows=[];previous=[];branches={}
    for i,t in enumerate(path):
        try:current=list(solver(t,tuple(previous)))
        except (ValueError,ArithmeticError,np.linalg.LinAlgError) as e:
            rows.append(dict(parameter=t,status="AMBIGUOUS_IDENTITY",reason=str(e),roots=[],report=None,branch_ids={}))
            previous=[];branches={};continue
        need(len(current)<=32 and all(isinstance(v,ModeSample) for v in current),"bounded samples")
        report=assign_step(previous,current,**kw) if i else None
        if i==0:
            if len({v.root_id for v in current})==len(current):
                near=float(kw.get("near_relative",1e-5))
                branches={v.root_id:"branch:"+v.root_id for v in current if v.validated and v.profile is not None and v.simple_line
                    and not any(v is not u and (v.sector,v.ell)==(u.sector,u.ell) and _near(v,u,near) for u in current)}
        else:
            branches={v["current"]:branches[v["previous"]] for v in report.assignments if v["previous"] in branches}
        rows.append(dict(parameter=t,status="ANCHOR_ROOTS_ONLY" if i==0 else
             "CONTINUOUS_LOCAL_BRANCH" if branches and not report.ambiguities else "AMBIGUOUS_IDENTITY",
             roots=current,report=report,branch_ids=dict(branches)))
        previous=current
    return dict(path=path,rows=rows,scope="local parameter edges; no global uniqueness or root-count proof")

def compare_path_refinement(coarse,fine):
    """Compare branch assignment on identical endpoint root IDs.
    A disagreement is ambiguity, not a reason to pick the nearer frequency.
    """
    a=coarse["rows"];b=fine["rows"]
    need(a and b and a[0]["parameter"]==b[0]["parameter"] and a[-1]["parameter"]==b[-1]["parameter"],"same endpoint parameters")
    x=a[-1]["branch_ids"];y=b[-1]["branch_ids"]
    keys=set(x)|set(y)
    disagree=sorted(k for k in keys if x.get(k)!=y.get(k))
    same_roots={v.root_id for v in a[-1]["roots"]}=={v.root_id for v in b[-1]["roots"]}
    return dict(status="REFINEMENT_AGREES" if same_roots and keys and not disagree else "AMBIGUOUS_IDENTITY",
                disagreements=disagree,coarse=x,fine=y,same_endpoint_roots=same_roots)
