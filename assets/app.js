"use strict";
// Route bookmarks from the former combined page, including module notes.
function followRecordLink() {
  const family = location.hash.match(/^#([bcdefg])\d+-/i);
  if (!family) return;
  const link = [...document.querySelectorAll("a[data-family]")].find(
    a => a.dataset.family.includes(family[1].toLowerCase())
  );
  if (link) location.replace(link.href + location.search + location.hash);
}
followRecordLink();
window.addEventListener("hashchange",followRecordLink);
const search=document.querySelector('#search');
const status=document.querySelector('#status');
if(search){
  const records=[...document.querySelectorAll('.record')];
  function filter(){
    const words=search.value.trim().toLowerCase().split(/\s+/).filter(Boolean);
    let count=0;
    for(const record of records){
      const visible=words.every(word=>record.dataset.search.includes(word))&&(!status || !status.value||record.dataset.status===status.value);
      record.hidden=!visible;if(visible)count++;
    }
    for(const group of document.querySelectorAll('.block-group')){
      group.hidden=!group.querySelector('.record:not([hidden])');
      document.querySelector('a[href="#'+group.id+'"]').hidden=group.hidden;
    }
    document.querySelector('#count').textContent=count+' '+(count===1?'record':'records');
    document.querySelector('#empty').hidden=count!==0;
  }
  search.addEventListener('input',filter);
  if(status)status.addEventListener('change',filter);
  window.addEventListener('hashchange',()=>{
    const target=document.getElementById(location.hash.slice(1));
    if(target && target.closest('[hidden]')){
      search.value='';
      if(status)status.value='';
      filter();
      target.scrollIntoView();
    }
  });
}
