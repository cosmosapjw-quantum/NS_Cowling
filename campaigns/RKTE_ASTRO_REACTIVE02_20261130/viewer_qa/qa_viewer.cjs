const fs=require('fs'),path=require('path');
const puppeteer=require('/home/cosmosapjw/.npm/_npx/4b4c857f6efdfb61/node_modules/puppeteer');
const ROOT='/home/cosmosapjw/research_runs/RKTE_ASTRO_REACTIVE02_20261130/viewer_qa';
(async()=>{
  const browser=await puppeteer.launch({executablePath:'/opt/google/chrome/chrome',headless:true,userDataDir:path.join(ROOT,'profile'),args:['--no-sandbox','--disable-dev-shm-usage']});
  const results={browser:await browser.version(),screens:[],console_errors:[],page_errors:[],network_requests:[]};
  for(const [name,width,height] of [['desktop',1320,1080],['mobile',430,932]]){
    const page=await browser.newPage();await page.setViewport({width,height,deviceScaleFactor:1});
    page.on('console',msg=>{if(msg.type()==='error')results.console_errors.push({name,text:msg.text()})});
    page.on('pageerror',e=>results.page_errors.push({name,text:String(e)}));
    await page.setRequestInterception(true);page.on('request',req=>{if(!req.url().startsWith('file:')&&!req.url().startsWith('data:')){results.network_requests.push(req.url());req.abort()}else req.continue()});
    await page.goto('file://'+path.join(ROOT,'RKTE_Stellar_Explorer.html'),{waitUntil:'load'});
    const initial=await page.evaluate(()=>({
      viewport:[innerWidth,innerHeight],documentWidth:document.documentElement.scrollWidth,
      horizontalOverflow:document.documentElement.scrollWidth>innerWidth,
      spin:document.getElementById('spin').value,inclination:document.getElementById('inc').value,
      background:document.getElementById('bgtext').textContent,tau:document.getElementById('tau').textContent,
      canvases:Array.from(document.querySelectorAll('canvas')).map(c=>{let a=c.getContext('2d').getImageData(0,0,c.width,c.height).data;let n=0;for(let i=0;i<a.length;i+=4)if(a[i]||a[i+1]||a[i+2])n++;return{id:c.id,width:c.width,height:c.height,nonblack:n}}),
      starOptions:Array.from(document.getElementById('star').options).map(x=>({value:x.value,text:x.textContent}))
    }));
    await page.screenshot({path:path.join(ROOT,'viewer_'+name+'_reference.png'),fullPage:true});
    await page.evaluate(()=>{
      let star=document.getElementById('star');star.value=Array.from(star.options).find(x=>x.textContent.includes('M3')).value;
      document.getElementById('temp').value=-.7;document.getElementById('phase').value=.7;image();growth();
    });
    const changed=await page.evaluate(()=>({star:document.getElementById('star').selectedOptions[0].textContent,background:document.getElementById('bgtext').textContent,temperature:document.getElementById('tempText').textContent,phase:document.getElementById('phaseText').textContent,tau:document.getElementById('tau').textContent,horizontalOverflow:document.documentElement.scrollWidth>innerWidth,
      expectedM:D.backgrounds[+document.getElementById('star').value].M,expectedR:D.backgrounds[+document.getElementById('star').value].R}));
    await page.screenshot({path:path.join(ROOT,'viewer_'+name+'.png'),fullPage:true});
    results.screens.push({name,initial,changed});await page.close();
  }
  await browser.close();fs.writeFileSync(path.join(ROOT,'viewer_browser_qa.json'),JSON.stringify(results,null,2)+'\n');
  console.log(JSON.stringify(results,null,2));if(results.console_errors.length||results.page_errors.length||results.network_requests.length||results.screens.some(x=>x.initial.horizontalOverflow||x.changed.horizontalOverflow||x.initial.canvases.some(c=>!c.nonblack)))process.exitCode=1;
})().catch(e=>{console.error(e);process.exitCode=2});
