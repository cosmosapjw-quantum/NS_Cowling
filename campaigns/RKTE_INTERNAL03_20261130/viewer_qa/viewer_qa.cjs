const fs=require('fs'),path=require('path'),assert=require('assert'),crypto=require('crypto');
const puppeteer=require(process.env.VIEWER_PUPPETEER||'/home/cosmosapjw/.npm/_npx/4b4c857f6efdfb61/node_modules/puppeteer');
const ROOT=process.env.VIEWER_ROOT||__dirname;
(async()=>{
 const file=path.join(ROOT,'Internal_Explorer.html');
 const browser=await puppeteer.launch({executablePath:process.env.VIEWER_CHROME||'/opt/google/chrome/chrome',headless:true,userDataDir:path.join(ROOT,'profile'),args:['--no-sandbox','--disable-dev-shm-usage']});
 const out={browser:await browser.version(),html_sha256:crypto.createHash('sha256').update(fs.readFileSync(file)).digest('hex'),screens:[],page_errors:[],console_errors:[],network_requests:[],limits:'One bounded desktop/mobile check; no scientific recalculation.'};
 for(const [name,width,height] of [['desktop',1320,1000],['mobile',390,844]]){
  const page=await browser.newPage();await page.setViewport({width,height,deviceScaleFactor:1});
  page.on('pageerror',e=>out.page_errors.push(String(e)));
  page.on('console',m=>{if(m.type()==='error')out.console_errors.push(m.text())});
  await page.setRequestInterception(true);page.on('request',req=>{const url=req.url();if(!url.startsWith('file:')&&!url.startsWith('data:')){out.network_requests.push(url);return req.abort()}return req.continue()});
  await page.goto('file://'+file,{waitUntil:'load'});
  await page.waitForFunction(()=>document.getElementById('ready').textContent.startsWith('준비됨'));
  await page.evaluate(async()=>{await Promise.all(Array.from(document.images).filter(im=>im.src).map(im=>{im.loading='eager';return im.decode()}))});
  const initial=await page.evaluate(()=>({
   overflow:document.documentElement.scrollWidth>innerWidth,
   viewport:[innerWidth,innerHeight],documentWidth:document.documentElement.scrollWidth,
   count:viewerAPI.DATA.stellar.crossover.length,
   growthPoints:document.querySelectorAll('#growthChart .sample').length,
   powerPoints:document.querySelectorAll('#powerChart .sample').length,
   rows:document.querySelectorAll('#starRows tr').length,
   gallery:document.querySelectorAll('#galleryItems img').length,
   galleryDecoded:Array.from(document.querySelectorAll('#galleryItems img')).every(im=>im.naturalWidth>0),
   Y:document.getElementById('metricY').textContent,P:document.getElementById('metricP').textContent,
   git:viewerAPI.DATA.git.revision,optical:viewerAPI.DATA.optical.models.map(m=>m.held_deviance),
   formulas:[-6,0,6].map(x=>({x,Y:viewerAPI.normalY(x),p:viewerAPI.normalP(x)}))
  }));
  assert.equal(initial.overflow,false);assert.equal(initial.count,27);assert.equal(initial.growthPoints,27);assert.equal(initial.powerPoints,27);
  assert.equal(initial.rows,9);assert.equal(initial.gallery,12);assert(initial.galleryDecoded);assert.equal(initial.Y,'1.0000');assert.equal(initial.P,'5.0000');
  assert.equal(initial.git,'0c517360ed12d7aa380c5145aa9e8608f02a3348');
  assert(Math.abs(initial.optical[0]-142.24958771586716)<1e-8);assert(Math.abs(initial.optical[1]-131.7512727645617)<1e-8);
  assert(Math.abs(initial.formulas[0].Y*initial.formulas[2].Y-1)<1e-12);
  await page.screenshot({path:path.join(ROOT,'viewer_'+name+'_initial.png'),fullPage:true});
  await page.focus('#xrange');await page.keyboard.press('ArrowRight');
  const keyboard=await page.$eval('#xnumber',el=>el.value);assert.equal(Number(keyboard),.05);
  await page.select('#theta','0.1');await page.focus('#xnumber');await page.keyboard.down('Control');await page.keyboard.press('a');await page.keyboard.up('Control');await page.keyboard.type('6');await page.keyboard.press('Tab');
  await page.click('#allpoints');await page.select('#fold','historical');
  const changed=await page.evaluate(()=>({
   overflow:document.documentElement.scrollWidth>innerWidth,
   points:document.querySelectorAll('#growthChart .sample').length,
   Y:document.getElementById('metricY').textContent,P:document.getElementById('metricP').textContent,
   sigma:document.getElementById('metricSigma').textContent,
   rheology:document.getElementById('rheoMetrics').textContent,
   warning:document.getElementById('rheoWarning').textContent
  }));
  assert.equal(changed.overflow,false);assert.equal(changed.points,9);assert.equal(changed.Y,'0.1623');assert.equal(changed.P,'5.9487');assert(changed.warning.includes('39.89'));
  await page.click('#galleryItems button');assert(await page.$eval('#imageDialog',el=>el.open));
  await page.keyboard.press('Escape');assert.equal(await page.$eval('#imageDialog',el=>el.open),false);
  await page.$eval('#explorer',el=>el.scrollIntoView({block:'start'}));
  await page.screenshot({path:path.join(ROOT,'viewer_'+name+'_changed.png'),fullPage:false});
  out.screens.push({name,initial,keyboard_slider_value:keyboard,changed,gallery_dialog_keyboard:true});await page.close();
 }
 await browser.close();assert.equal(out.page_errors.length,0);assert.equal(out.console_errors.length,0);assert.equal(out.network_requests.length,0);
 out.status='bounded_real_browser_checks_passed';
 fs.writeFileSync(path.join(ROOT,'viewer_browser_qa.json'),JSON.stringify(out,null,2)+'\n');console.log(JSON.stringify(out,null,2));
})().catch(e=>{console.error(e);process.exitCode=1});
