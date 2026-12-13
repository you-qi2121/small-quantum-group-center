"use strict";
const search=document.querySelector('#search');
const status=document.querySelector('#status');
if(search&&status){
  const records=[...document.querySelectorAll('.record')];
  function filter(){
    const words=search.value.trim().toLowerCase().split(/\s+/).filter(Boolean);
    let count=0;
    for(const record of records){
      const visible=words.every(word=>record.dataset.search.includes(word))&&(!status.value||record.dataset.status===status.value);
      record.hidden=!visible;if(visible)count++;
    }
    document.querySelector('#count').textContent=count+' '+(count===1?'record':'records');
    document.querySelector('#empty').hidden=count!==0;
  }
  search.addEventListener('input',filter);status.addEventListener('change',filter);
}
