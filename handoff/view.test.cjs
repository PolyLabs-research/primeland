// Optional browser checks for the standalone project file.
const { chromium } = require('playwright');
const assert = require('node:assert/strict');
const { pathToFileURL } = require('node:url');
const path = require('node:path');
(async()=>{
  const browser=await chromium.launch({headless:true,executablePath:process.env.CHROME_PATH});
  try{
    for(const width of [320,390,1366]){
      const page=await browser.newPage({viewport:{width,height:900},hasTouch:width<500,
        colorScheme:width<500?'light':'dark',offline:true});
      const errors=[];
      page.on('console',msg=>{if(msg.type()==='error')errors.push(msg.text())});
      page.on('pageerror',err=>errors.push(err.message));
      page.on('request',req=>{if(!req.url().startsWith('file:'))errors.push(req.url())});
      await page.goto(pathToFileURL(path.join(__dirname,'rare-misses.html')).href);
      const text=id=>page.locator('#'+id).innerText();
      assert.equal(await text('guess'),'1.06%');
      assert.equal(await text('actual'),'1.20%');
      if(process.env.SCREEN_DIR)await page.screenshot({path:path.join(process.env.SCREEN_DIR,width+'.png'),fullPage:true});
      for(const [bits,values] of [['80',['8.73%','1.94%','1.13%','Untested','0.59%']],
                                 ['128',['6.02%','1.91%','1.20%','Untested','0.62%']]]){
        await page.selectOption('#bits',bits);
        await page.locator('#k').press('Home');
        for(let i=0;i<5;i++){
          if(i)await page.locator('#k').press('ArrowRight');
          assert.equal(await text('actual'),values[i]);
          assert.equal(await page.locator('#plot .point').count(),4);
          assert.equal(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth),true);
          assert.equal((await text('interval')).length>0,i!==3);
        }
        const point=page.locator('#plot .point').nth(1);
        if(width<500) await point.tap(); else await point.click();
        assert.equal(await text('actual'),values[1]);
      }
      assert.deepEqual(errors,[]);
      await page.close();
      console.log(width,'offline checks passed');
    }
  }finally{await browser.close()}
})().catch(err=>{console.error(err);process.exitCode=1});
