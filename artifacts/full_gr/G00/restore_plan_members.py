"""Recover the original plan's machine-readable members from its exact text.
All recovered members must match SHA256 of the original generated pack.
No scientific execution or status update here.
"""
import ast,json,re,hashlib,sys
from pathlib import Path
P=Path(sys.argv[1]); plan=P.read_text(); S=Path(sys.argv[2]);S.mkdir(parents=True,exist_ok=True)
def write(n,x):
    b=(json.dumps(x,ensure_ascii=False,indent=2)+'\n').encode();(S/n).write_bytes(b);print(n,len(b),hashlib.sha256(b).hexdigest())
def one(p,t):
    a=re.findall(p,t,re.M);assert len(a)==1,(p,a);return a[0]
spec=plan.split('# Part I. 설계 명세\n\n',1)[1].split('\n\n# Part II. 고정 DAG와 실행 순서',1)[0]
if not spec.endswith('\n'):spec+='\n'
(S/'SPEC.md').write_text(spec)
parts=re.split(r'^## (G\d\d)\. (.+)$',plan,flags=re.M);assert len(parts)==97
nodes=[]
for i in range(1,len(parts),3):
    id,title,t=parts[i:i+3]
    dep,profile=one(r'^\*\*선행:\*\* (.*?) · \*\*상태:\*\* PLANNED / NOT_RUN · \*\*수치 프로필:\*\* (\w+)$',t)
    deps=[] if dep=='없음' else dep.split(', ')
    paths=re.findall(r'^- \x60([^\x60]+)\x60$',t.split('**제안 파일 책임:**',1)[1].split('**소비/생산 interface:**',1)[0],re.M)
    it={}
    for k,v in re.findall(r'^- (exports|consumes|produces): (.+)$',t,re.M):it.setdefault(k,[]).extend(re.findall(r'\x60([^\x60]+)\x60',v))
    ac=[dict(id=k,criterion=v,status='NOT_RUN',required_evidence=True) for k,v in re.findall(r'^- \*\*(AC-G\d\d-\d\d) \[NOT_RUN\]\*\* — (.+)$',t,re.M)]
    if 20<=int(id[1:])<=30:ac=[dict(id=x['id'],criterion=x['criterion'],status=x['status'],evidence_required=True,required_evidence=True) for x in ac]
    seq=lambda prefix:[dict(id=k,instruction=v,status='NOT_RUN') for k,v in re.findall(r'^- \[ \] \*\*('+prefix+r'\d+)\*\* (.+)$',t,re.M)]
    command=one(r'^\x60\x60\x60bash\n([^\n]+)\n\x60\x60\x60$',t)
    stop=one(r'^\*\*종료/중단 조건:\*\* (.+)$',t)
    sources=re.findall(r'^- (.+)$',t.split('**원전/입력:**',1)[1],re.M)
    nodes.append(dict(id=id,title=title,depends_on=deps,status='PLANNED',execution_status='NOT_RUN',goal=one(r'^\*\*목표:\*\* (.+)$',t),theory_output=one(r'^\*\*이론 산출물:\*\* (.+)$',t),proposed_paths=paths,interfaces=it,acceptance=ac,R=seq('R'),C=seq('C'),resource_profile=profile,verification_commands=[dict(command=command,status='PROPOSED_NOT_RUN',expected='Focused software assertions pass; scientific AC still require their named independent evidence.')],stop=stop,sources=sources))
    if id=='G23':nodes[-1]['source_caveats']=ast.literal_eval(one(r'^\*\*원전의 제한:\*\* (.+)$',t))
d=dict(schema='ns_cowling.full_gr.research_plan.v1',epoch='full-gr-general-modes-v1-20261201',proposal_status='PROPOSED',source_baseline='c78870f9127ef657a88f54751b6887bf5d3a5558',node_count=32,edge_count=95,acceptance_count=128,theory_instruction_count=320,coding_instruction_count=320,topology_sha256='28afb6e37235163b4c44178b920c6b3777b1a0f678f0ca9b686d64d9c9c67de8',automatic_node_creation=False,next_proposed_node='G00',milestones={'G19':'SPHERICAL_GR','G24':'ROTATING_GR','G31':'GENERAL_MATTER'},public_interfaces=re.search(r'~~~python\n(.*?)\n~~~',spec,re.S).group(1).splitlines(),resource_profiles={'L':dict(wall_seconds=600,max_processes=2,memory_gib=2),'S':dict(wall_seconds=7200,max_cases=64,operator_evaluations=200000,max_processes=2,memory_gib=8),'R':dict(wall_seconds=28800,max_jobs=18,resolution_levels=3,max_processes=2,memory_gib=24),'M':dict(wall_seconds=86400,max_jobs=18,resolution_levels=3,max_processes=2,memory_gib=24)},resource_policy='Proposed per-campaign ceilings, not development-duration promises. Preflight memory <=50% of observed MemAvailable; incomplete coverage is retained.',nodes=nodes)
write('dag_lock.json',d)
sources=[]
for k,c,scope in re.findall(r'^\| (P\d\d) \| (.*?) \| (.*?) \|$',spec,re.M):
    sources.append(dict(id=k,citation_markdown=c,urls=re.findall(r'\]\((https?://[^)]+)\)',c),adoption_scope=scope,numeric_reproduction='NOT_RUN'))
write('source_registry.json',dict(sources=sources,status='source-inspected planning; not a full derivation certificate'))
