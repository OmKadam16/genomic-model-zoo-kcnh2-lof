import asyncio, json, sys
from mcp import ClientSession, StdioServerParameters
from mcp.client.stdio import stdio_client
async def main():
    params=StdioServerParameters(command=sys.executable,args=['mcp_server/kcnh2_server.py'])
    async with stdio_client(params) as (r,w):
        async with ClientSession(r,w) as s:
            await s.initialize()
            tools=await s.list_tools(); print('tools',sorted(t.name for t in tools.tools))
            res=await s.call_tool('score_kcnh2_variants',{'variants':['A561V','G56Q','V535N']})
            d=json.loads(res.content[0].text); 
            for x in d['results']: print({k:x.get(k) for k in('variant','p_abnormal_trafficking','evidence_category','in_training','split','measured_trafficking_pct_wt','error')})
            print('caveats present',bool(d['caveats']))
            info=await s.call_tool('kcnh2_model_info',{}); print('info ok',json.loads(info.content[0].text)['validation']['auroc_model'])
asyncio.run(main())
