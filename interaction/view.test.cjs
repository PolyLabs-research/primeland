// Optional offline smoke test. Run with Node and Playwright installed.
const {chromium} = require('playwright');
const assert = require('node:assert/strict');
const {pathToFileURL} = require('node:url');
const path = require('node:path');

(async()=>{
  const browser=await chromium.launch({headless:true,executablePath:process.env.CHROME_PATH});
  try {
    for(const width of [390,1366]){
      const page=await browser.newPage({viewport:{width,height:900},hasTouch:width<500,
        colorScheme:width<500?'light':'dark',offline:true});
      const errors=[];
      page.on('console',msg=>{if(msg.type()==='error')errors.push(msg.text())});
      page.on('pageerror',e=>errors.push(e.message));
      page.on('request',r=>{if(!r.url().startsWith('file:'))errors.push(r.url())});
      await page.goto(pathToFileURL(path.join(__dirname,'prime-interaction.html')).href);
      const value=id=>page.locator('#'+id).innerText();
      assert.equal(await value('gain'),'60.0%');
      if(process.env.SCREEN_DIR)await page.screenshot({path:path.join(process.env.SCREEN_DIR,width+'.png'),fullPage:true});
      for(const panel of [1,0]){
        await page.selectOption('#panel',{index:panel});
        for(const mode of [0,1,2]) {
          await page.selectOption('#mode',{index:mode});
          for(const i of [0,1,2,3,4,5,6,7,8,9]){
            await page.locator('#limit').evaluate((el,i)=>{el.value=i;el.dispatchEvent(new Event('input'))},i);
            assert.equal(await value('cut'),String(2**i));
            assert.equal(await page.evaluate(()=>document.documentElement.scrollWidth),width);
          }
        }
        assert.equal(await value('gain'),panel?'96.1%':'92.3%');
        const pos={position:{x:178,y:117}};
        if(width===390)await page.tap('#map',pos);else await page.click('#map',pos);
        assert.notEqual(await page.locator('#p').inputValue(),panel?'2003':'3221');
        const selected=await page.locator('#q').inputValue();
        await page.click('#trace',{position:{x:70,y:99}});
        assert.notEqual(await page.locator('#q').inputValue(),selected);
        await page.selectOption('#p',{index:3});
        await page.selectOption('#q',{index:5});
        const [a,b,r]=await Promise.all(['actual','estimate','left'].map(async t=>Number((await value(t)).replace('−','-'))));
        assert(Math.abs(a-b-r)<0.016);
        assert(await page.evaluate(()=>[...document.querySelectorAll('canvas')].every(c=>c.getContext('2d').getImageData(0,0,c.width,c.height).data.some(x=>x))));
      }
      assert.deepEqual(errors,[]);
      console.log(width,'passed');
      await page.close();
    }
  } finally {await browser.close()}
})().catch(e=>{console.error(e);process.exitCode=1});
