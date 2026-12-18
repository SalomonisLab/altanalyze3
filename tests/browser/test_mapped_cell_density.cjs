const assert=require('node:assert/strict'),fs=require('node:fs'),vm=require('node:vm'),path=require('node:path');
const code=fs.readFileSync(path.join(__dirname,'../../altanalyze3/components/cellHarmony/webapp/static/app.js'),'utf8');
let plotted;
const ctx=vm.createContext({console,Math,Number,Array,Object,String,
  document:{getElementById:()=>({})},updateBaselineFilterSummaries:()=>{},panelPlotId:p=>p,
  setUmapPanelSummary:()=>{},Plotly:{newPlot:(id,traces,layout)=>plotted={traces,layout}},
  buildParentUmapAxes:p=>({xaxis:{range:p.coordinate_bounds.x,autorange:false},yaxis:{range:p.coordinate_bounds.y,autorange:false}})});
vm.runInContext(code.slice(code.indexOf('function renderPanelUmap('),code.indexOf('function renderPanelExpression(')),ctx);
const payload={reference:[{x:0,y:0,barcode:'ref',population:'Atlas state'}],
  query:[{x:2,y:3,barcode:'dense',population:'State A',density_percent:4},
         {x:4,y:5,barcode:'sparse',population:'State B',density_percent:.1}],
  density:{color_max:4,colors:['#fee5d9','#67000d']},coordinate_bounds:{x:[-10,10],y:[-20,20]}};
const before=JSON.stringify(payload);
ctx.renderPanelUmap('panel',payload,'relative',1);
assert.equal(JSON.stringify(payload),before,'rendering must not sort or modify cached source points');
assert.equal(plotted.traces[0].marker.color,'#dedede');
assert.deepEqual(Array.from(plotted.traces[1].marker.color),[.1,4]);
assert.deepEqual(Array.from(plotted.traces[1].x),[4,2]);
assert(plotted.traces.every(t=>t.mode==='markers' && !t.showlegend));
assert.equal(plotted.layout.annotations.length,0);
assert.deepEqual(plotted.layout.xaxis.range,payload.coordinate_bounds.x);
assert.equal(plotted.layout.yaxis.scaleanchor,'x');
assert.equal(plotted.traces[1].marker.colorscale[0][1],'#fee5d9');
assert.equal(plotted.traces[1].marker.colorscale.at(-1)[1],'#67000d');
ctx.renderPanelUmap('panel',{...payload,query:[]},'relative',1);
assert.equal(plotted.traces[1].marker.showscale,false);
console.log('Mapped-cell density: stable atlas frame, red gradient, no labels, preserved hover identities and empty selections.');
